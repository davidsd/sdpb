//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#include "../Dual_Constraint_Group.hxx"
#include "sdpb_util/assert.hxx"

#include <algorithm>
#include <cstring>

void write_block_json(std::ostream &output_stream,
                      const Dual_Constraint_Group &group);

std::array<El::Matrix<El::BigFloat>, 2>
sample_bilinear_basis(const std::array<Polynomial_Vector, 2> &bilinear_basis,
                      const std::vector<El::BigFloat> &sample_points,
                      const std::vector<El::BigFloat> &sample_scalings);

// Construct a Dual_Constraint_Group from a Polynomial_Vector_Matrix by
// sampling the matrix at the appropriate number of points, as
// described in SDP.h:
//
//   (1,y) . M(x) is positive semidefinite
//
// is equivalent to
//
//   Tr(A_p Y) + (B y)_p = c_p
//
// for tuples p = (r,s,k).
//
namespace
{
  // A group can enter its next block on some ranks before the old owner
  // finishes draining results. When ownership rotates, an input from the
  // new owner must never satisfy the old owner's ANY_SOURCE result receive.
  constexpr int polynomial_tag = 1369;
  constexpr int sample_tag = 1370;

  // bytes between two ranks of the group, in pieces of at most 1 GiB (MPI counts are int)
  void send_bytes(const std::vector<El::byte> &buf, const int dest,
                  const int tag, const El::mpi::Comm &comm)
  {
    const unsigned long long n = buf.size();
    MPI_Send(&n, 1, MPI_UNSIGNED_LONG_LONG, dest, tag, comm.comm);
    for(size_t at = 0; at < buf.size(); at += size_t(1) << 30)
      MPI_Send(buf.data() + at,
               int(std::min(buf.size() - at, size_t(1) << 30)), MPI_BYTE,
               dest, tag, comm.comm);
  }
  std::vector<El::byte> recv_bytes(int &source, const int tag,
                                   const El::mpi::Comm &comm)
  {
    unsigned long long n = 0;
    MPI_Status status;
    MPI_Recv(&n, 1, MPI_UNSIGNED_LONG_LONG, source, tag, comm.comm, &status);
    source = status.MPI_SOURCE;
    std::vector<El::byte> buf(n);
    for(size_t at = 0; at < buf.size(); at += size_t(1) << 30)
      MPI_Recv(buf.data() + at,
               int(std::min(buf.size() - at, size_t(1) << 30)), MPI_BYTE,
               source, tag, comm.comm, MPI_STATUS_IGNORE);
    return buf;
  }
}

Sampled_Segments::Sampled_Segments(const Polynomial_Vector_Matrix &m)
    : width(m.polynomials(0, 0).size() - 1),
      pairs(m.polynomials.Height() * (m.polynomials.Height() + 1) / 2),
      length(m.sample_points.size()), offsets(width * pairs, absent)
{
  size_t next = 0;
  for(size_t col = 0; col < width; ++col)
    {
      size_t pair = 0;
      for(size_t c = 0; c < m.polynomials.Width(); ++c)
        for(size_t r = 0; r <= c; ++r, ++pair)
          {
            const auto &coeffs = m.is_sampled()
              ? m.sampled_values.value()(r, c)[col + 1]
              : m.polynomials(r, c)[col + 1].coefficients;
            if(std::any_of(coeffs.begin(), coeffs.end(),
                           [](const El::BigFloat &v) { return v.Sign() != 0; }))
              {
                offsets[col * pairs + pair] = next;
                next += length;
              }
          }
    }
  values.resize(next);
}

// Populate B and c by sampling the polynomial matrix: rows p = (pair index) * num_points + k over the pairs r <= c (c outer)
// and the sample points x_k.
//
// With a group (comm of several ranks; m on the owner only, null on the others), the owner gives each rank of the
// group a contiguous range of B's columns, balanced by their number of coefficients (Horner's work), with those columns'
// polynomials and the sample points and scalings; each value is computed by the same expression as on one rank and sent back
// in El::BigFloat's serialization (its limbs: exact), so B and c are the same bits whatever the group's size. Before this the
// owner sampled alone while the ranks that had read the part with it waited (f1's largest part: ~30 s of call 1). Every rank
// of comm calls this for the same blocks in the same order.
static void sample_constraints(const Polynomial_Vector_Matrix *m,
                        const El::mpi::Comm &comm, const int owner,
                        Dual_Constraint_Group &group)
{
  const int size = comm.Size(), rank = comm.Rank();
  const bool is_owner = rank == owner;
  ASSERT(is_owner == (m != nullptr), "sample_constraints: the owner ", owner,
         " holds the matrix, rank ", rank, (m != nullptr ? " has one" : " has none"));
  // dim, num_points, vector_dim, then the size + 1 bounds of the shares' columns (share s: rank owner + s)
  std::vector<unsigned long long> header(3 + size + 2, 0);
  if(is_owner)
    {
      const auto &polys = m->polynomials;
      ASSERT_EQUAL(polys.Height(), polys.Width());
      const size_t dim = polys.Height(), vector_dim = polys(0, 0).size();
      header[0] = dim;
      header[1] = m->sample_points.size();
      header[2] = vector_dim;
      header.back() = m->is_sampled();
      std::vector<double> cost(vector_dim, 0);
      double total = 0;
      for(size_t c = 0; c < dim; ++c)
        for(size_t r = 0; r <= c; ++r)
          for(size_t n = 1; n < vector_dim; ++n)
            {
              cost[n] += polys(r, c)[n].coefficients.size();
              total += polys(r, c)[n].coefficients.size();
            }
      header[3] = 1;
      size_t n = 1;
      double before = 0;
      for(int s = 1; s < size; ++s)
        {
          while(n < vector_dim && before < total * s / size)
            before += cost[n++];
          header[3 + s] = n;
        }
      header[3 + size] = std::max<size_t>(vector_dim, 1);
    }
  if(size > 1)
    MPI_Bcast(header.data(), header.size(), MPI_UNSIGNED_LONG_LONG, owner,
              comm.comm);
  const size_t dim = header[0], num_points = header[1],
               vector_dim = header[2], npairs = dim * (dim + 1) / 2,
               rows = num_points * npairs;
  if(header.back())
    {
      // The producer already evaluated the polynomials on the approximation
      // grid. Scale on their owner, then use the usual encoding and writer.
      if(!is_owner)
        return;
      if(!group.segments)
        group.constraint_matrix.Resize(rows, vector_dim - 1);
      group.constraint_constants.resize(rows);
      const auto &samples = m->sampled_values.value();
      for(size_t c = 0; c < dim; ++c)
        for(size_t r = 0; r <= c; ++r)
          {
            const size_t pair = c * (c + 1) / 2 + r;
            const auto &v = samples(r, c);
            for(size_t k = 0; k < num_points; ++k)
              if(!v[0].empty())
                group.constraint_constants[pair * num_points + k]
                  = m->sample_scalings[k] * v[0][k];
            for(size_t n = 1; n < vector_dim; ++n)
              if(auto *dst = group.sample_segment(pair, n - 1))
                for(size_t k = 0; k < num_points; ++k)
                  dst[k] = v[n].empty() ? El::BigFloat(0)
                                        : El::BigFloat(-m->sample_scalings[k] * v[n][k]);
          }
      return;
    }
  const size_t share = (rank - owner + size) % size;
  const size_t bf_size = El::BigFloat().SerializedSize();

  if(is_owner)
    {
      const auto &polys = m->polynomials;
      group.constraint_constants.resize(rows);
      if(!group.segments)
        group.constraint_matrix.Resize(rows, vector_dim - 1);
      // The points and scalings, and to each share its columns' polynomials (count, coefficients) in (n, pair) order
      if(size > 1)
        {
          std::vector<El::byte> buf(2 * num_points * bf_size);
          for(size_t k = 0; k < num_points; ++k)
            {
              m->sample_points.at(k).Serialize(buf.data() + 2 * k * bf_size);
              m->sample_scalings.at(k).Serialize(buf.data()
                                                 + (2 * k + 1) * bf_size);
            }
          MPI_Bcast(buf.data(), int(buf.size()), MPI_BYTE, owner, comm.comm);
        }
      // One outstanding piece per helper. Bound both the polynomial message
      // and its sampled values by about 1 MiB (at least one whole column).
      // A helper finishing a piece can always send its answer: the owner
      // only gives it another piece after draining the previous answer.
      constexpr size_t piece_bytes = 1 << 20;
      std::vector<size_t> begin(size), end(size);
      auto dispatch = [&](const int s) {
        const size_t limit = header[4 + s];
        std::vector<El::byte> buf;
        size_t n = begin[s];
        for(; n < limit; ++n)
          {
            size_t bytes = npairs * sizeof(uint64_t);
            for(size_t c = 0; c < dim; ++c)
              for(size_t r = 0; r <= c; ++r)
                bytes += polys(r, c)[n].coefficients.size() * bf_size;
            if(n > begin[s] && (buf.size() + bytes > piece_bytes
                               || (n - begin[s] + 1) * rows * bf_size > piece_bytes))
              break;
            size_t at = buf.size();
            buf.resize(at + bytes);
            for(size_t c = 0; c < dim; ++c)
              for(size_t r = 0; r <= c; ++r)
                {
                  const auto &cs = polys(r, c)[n].coefficients;
                  const size_t pair = c * (c + 1) / 2 + r;
                  const uint64_t count = group.sample_segment(pair, n - 1)
                                           ? cs.size() : 0;
                  std::memcpy(buf.data() + at, &count, sizeof count);
                  at += sizeof count;
                  for(size_t i = 0; i < count; ++i)
                    {
                      cs[i].Serialize(buf.data() + at);
                      at += bf_size;
                    }
                }
            buf.resize(at);
          }
        end[s] = n;
        send_bytes(buf, (owner + s) % size, polynomial_tag, comm);
      };
      int active = 0;
      for(int s = 1; s < size; ++s)
        {
          begin[s] = header[3 + s];
          if(begin[s] < header[4 + s])
            {
              dispatch(s);
              ++active;
            }
        }
      // c, and the owner's own columns
      const size_t lo = header[3], hi = header[4];
      size_t pair = 0;
      for(size_t c = 0; c < dim; ++c)
        for(size_t r = 0; r <= c; ++r, ++pair)
          {
            for(size_t k = 0; k < num_points; ++k)
              group.constraint_constants[pair * num_points + k]
                = m->sample_scalings.at(k) * polys(r, c)[0](m->sample_points.at(k));
            for(size_t n = lo; n < hi; ++n)
              if(auto *dst = group.sample_segment(pair, n - 1))
                for(size_t k = 0; k < num_points; ++k)
                  {
                    const El::BigFloat value = -m->sample_scalings.at(k)
                                               * polys(r, c)[n](m->sample_points.at(k));
                    dst[k] = value; // Matrix::Set copies the computed value.
                  }
          }
      while(active > 0)
        {
          int source = MPI_ANY_SOURCE;
          const auto buf = recv_bytes(source, sample_tag, comm);
          const int s = (source - owner + size) % size;
          size_t at = 0;
          El::BigFloat value;
          for(size_t n = begin[s]; n < end[s]; ++n)
            for(size_t pair = 0; pair < npairs; ++pair)
              if(auto *dst = group.sample_segment(pair, n - 1))
                {
                  ASSERT(num_points <= (buf.size() - at) / bf_size);
                  for(size_t k = 0; k < num_points; ++k, at += bf_size)
                    {
                      value.Deserialize(buf.data() + at);
                      dst[k] = value;
                    }
                }
          ASSERT_EQUAL(buf.size(), at);
          begin[s] = end[s];
          if(begin[s] < header[4 + s])
            dispatch(s);
          else
            --active;
        }
      return;
    }

  // A helper: its columns' values, sent back to the owner
  std::vector<El::BigFloat> points(num_points), scalings(num_points);
  {
    std::vector<El::byte> buf(2 * num_points * bf_size);
    MPI_Bcast(buf.data(), int(buf.size()), MPI_BYTE, owner, comm.comm);
    for(size_t k = 0; k < num_points; ++k)
      {
        points[k].Deserialize(buf.data() + 2 * k * bf_size);
        scalings[k].Deserialize(buf.data() + (2 * k + 1) * bf_size);
      }
  }
  const size_t lo = header[3 + share], hi = header[4 + share];
  size_t n = lo;
  while(n < hi)
    {
      int source = owner;
      const auto buf = recv_bytes(source, polynomial_tag, comm);
      size_t at = 0;
      std::vector<El::byte> out;
      while(at < buf.size())
        {
          ASSERT(n < hi, "sample_constraints: too many columns");
          for(size_t pair = 0; pair < npairs; ++pair)
            {
              uint64_t count;
              ASSERT(sizeof count <= buf.size() - at);
              std::memcpy(&count, buf.data() + at, sizeof count);
              at += sizeof count;
              ASSERT(count <= (buf.size() - at) / bf_size);
              if(count == 0)
                continue; // structural zero: no result bytes for this segment
              size_t dest = out.size();
              out.resize(dest + num_points * bf_size);
              Polynomial poly(count, 0);
              for(auto &coefficient : poly.coefficients)
                {
                  coefficient.Deserialize(buf.data() + at);
                  at += bf_size;
                }
              for(size_t k = 0; k < num_points; ++k, dest += bf_size)
                {
                  const El::BigFloat value = -scalings[k] * poly(points[k]);
                  value.Serialize(out.data() + dest);
                }
            }
          ++n;
        }
      send_bytes(out, owner, sample_tag, comm);
    }
}

void help_sample_constraints(const El::mpi::Comm &comm, const int owner)
{
  Dual_Constraint_Group unused;
  sample_constraints(nullptr, comm, owner, unused);
}

Dual_Constraint_Group::Dual_Constraint_Group(
  const size_t &Block_index, const Polynomial_Vector_Matrix &m,
  const size_t num_nodes_at_infinity, const El::mpi::Comm &sampling_comm,
  const bool stream)
    : block_index(Block_index),
      dim(m.polynomials.Height()),
      num_points(m.sample_points.size())
{
  ASSERT_EQUAL(m.polynomials.Height(), m.polynomials.Width());
  ASSERT(!m.is_sampled() || num_nodes_at_infinity == 0,
         "Nodes at infinity require polynomial input");
  if(stream && num_nodes_at_infinity == 0)
    segments.emplace(m);
  sample_constraints(&m, sampling_comm, sampling_comm.Rank(), *this);

  apply_nodes_at_infinity(*this, m, num_nodes_at_infinity);

  if(!m.encoding_points.empty())
    {
      // pmp2sdp --encodingPoints: B and c above are the block at its
      // approximation points; write it at the encoding points.
      // The block's scale in the default encoding (its rows above,
      // and the bilinear bases it would have), for SDPB's start scale
      default_column_log2 = column_log2_max_abs(*this);
      default_basis_log2 = basis_log2_scale(sample_bilinear_basis(
        m.bilinear_basis, m.sample_points, m.reduced_sample_scalings)[0]);
      encoding_digits_lost = reencode_dual_constraint_group(
        *this, m.sample_points, m.reduced_sample_scalings, m.encoding_points,
        m.encoding_scalings,
        {m.bilinear_basis[0].size(), m.bilinear_basis[1].size()});
      return;
    }

  // The matrix Y has two blocks Y_1, Y_2.  The bilinear_bases for the
  // constraint matrices A_p are given by sampling the following
  // vectors for each block:
  //
  //   Y_1: {q_0(x), ..., q_delta1(x)}
  //   Y_2: {\sqrt(x) q_0(x), ..., \sqrt(x) q_delta2(x)

  bilinear_bases = sample_bilinear_basis(m.bilinear_basis, m.sample_points,
                                         m.reduced_sample_scalings);
  // A block of degree 0 is not re-encoded under the two-set encoding
  // (only rescaled by scale_degree_0_blocks): this is its default scale
  if(num_points < 2)
    {
      default_column_log2 = column_log2_max_abs(*this);
      default_basis_log2 = basis_log2_scale(bilinear_bases[0]);
    }
}

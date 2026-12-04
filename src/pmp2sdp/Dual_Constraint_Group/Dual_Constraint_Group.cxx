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
  // bytes between two ranks of the group, in pieces of at most 1 GiB (MPI counts are int)
  void send_bytes(const std::vector<El::byte> &buf, const int dest,
                  const El::mpi::Comm &comm)
  {
    const unsigned long long n = buf.size();
    MPI_Send(&n, 1, MPI_UNSIGNED_LONG_LONG, dest, 1369, comm.comm);
    for(size_t at = 0; at < buf.size(); at += size_t(1) << 30)
      MPI_Send(buf.data() + at,
               int(std::min(buf.size() - at, size_t(1) << 30)), MPI_BYTE,
               dest, 1369, comm.comm);
  }
  std::vector<El::byte> recv_bytes(const int source, const El::mpi::Comm &comm)
  {
    unsigned long long n = 0;
    MPI_Recv(&n, 1, MPI_UNSIGNED_LONG_LONG, source, 1369, comm.comm,
             MPI_STATUS_IGNORE);
    std::vector<El::byte> buf(n);
    for(size_t at = 0; at < buf.size(); at += size_t(1) << 30)
      MPI_Recv(buf.data() + at,
               int(std::min(buf.size() - at, size_t(1) << 30)), MPI_BYTE,
               source, 1369, comm.comm, MPI_STATUS_IGNORE);
    return buf;
  }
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
void sample_constraints(const Polynomial_Vector_Matrix *m,
                        const El::mpi::Comm &comm, const int owner,
                        std::vector<El::BigFloat> &constants,
                        El::Matrix<El::BigFloat> &matrix)
{
  const int size = comm.Size(), rank = comm.Rank();
  const bool is_owner = rank == owner;
  ASSERT(is_owner == (m != nullptr), "sample_constraints: the owner ", owner,
         " holds the matrix, rank ", rank, (m != nullptr ? " has one" : " has none"));
  // dim, num_points, vector_dim, then the size + 1 bounds of the shares' columns (share s: rank owner + s)
  std::vector<unsigned long long> header(3 + size + 1, 0);
  if(is_owner)
    {
      const auto &polys = m->polynomials;
      ASSERT_EQUAL(polys.Height(), polys.Width());
      const size_t dim = polys.Height(), vector_dim = polys(0, 0).size();
      header[0] = dim;
      header[1] = m->sample_points.size();
      header[2] = vector_dim;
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
  const size_t share = (rank - owner + size) % size;
  const size_t bf_size = El::BigFloat().SerializedSize();

  if(is_owner)
    {
      const auto &polys = m->polynomials;
      constants.resize(rows);
      matrix.Resize(rows, vector_dim - 1);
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
      for(int s = 1; s < size; ++s)
        {
          std::vector<El::byte> buf;
          for(size_t n = header[3 + s]; n < header[4 + s]; ++n)
            for(size_t c = 0; c < dim; c++)
              for(size_t r = 0; r <= c; r++)
                {
                  const auto &cs = polys(r, c)[n].coefficients;
                  const uint64_t count = cs.size();
                  const size_t at = buf.size();
                  buf.resize(at + sizeof count + count * bf_size);
                  std::memcpy(buf.data() + at, &count, sizeof count);
                  for(size_t i = 0; i < count; ++i)
                    cs[i].Serialize(buf.data() + at + sizeof count + i * bf_size);
                }
          send_bytes(buf, (owner + s) % size, comm);
        }
      // c, and the owner's own columns
      const size_t lo = header[3], hi = header[4];
      int p = 0;
      for(size_t c = 0; c < dim; c++)
        {
          for(size_t r = 0; r <= c; r++)
            {
              for(size_t k = 0; k < num_points; k++)
                {
                  const El::BigFloat &x = m->sample_points.at(k);
                  const El::BigFloat &scale = m->sample_scalings.at(k);
                  constants[p] = scale * polys(r, c)[0](x);
                  for(size_t n = lo; n < hi; ++n)
                    {
                      matrix.Set(p, n - 1, -scale * polys(r, c)[n](x));
                    }
                  ++p;
                }
            }
        }
      // The others' columns, (n, p) order
      for(int s = 1; s < size; ++s)
        {
          const auto buf = recv_bytes((owner + s) % size, comm);
          const size_t lo_s = header[3 + s], hi_s = header[4 + s];
          ASSERT_EQUAL(buf.size(), (hi_s - lo_s) * rows * bf_size,
                       "sample_constraints: share ", s, "'s values");
          El::BigFloat v;
          size_t at = 0;
          for(size_t n = lo_s; n < hi_s; ++n)
            for(size_t q = 0; q < rows; ++q, at += bf_size)
              {
                v.Deserialize(buf.data() + at);
                matrix.Set(q, n - 1, v);
              }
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
  std::vector<Polynomial> mine((hi - lo) * npairs);
  {
    const auto buf = recv_bytes(owner, comm);
    size_t at = 0;
    for(auto &poly : mine)
      {
        uint64_t count = 0;
        ASSERT(at + sizeof count <= buf.size(), "sample_constraints: a truncated share");
        std::memcpy(&count, buf.data() + at, sizeof count);
        at += sizeof count;
        ASSERT(at + count * bf_size <= buf.size(), "sample_constraints: a truncated share");
        poly.coefficients.resize(count);
        for(size_t i = 0; i < count; ++i, at += bf_size)
          poly.coefficients[i].Deserialize(buf.data() + at);
      }
    ASSERT_EQUAL(at, buf.size(), "sample_constraints: the share's polynomials");
  }
  std::vector<El::byte> out((hi - lo) * rows * bf_size);
  size_t at = 0;
  for(size_t n = lo; n < hi; ++n)
    {
      size_t pair = 0;
      for(size_t c = 0; c < dim; c++)
        for(size_t r = 0; r <= c; r++, ++pair)
          {
            const Polynomial &poly = mine[(n - lo) * npairs + pair];
            for(size_t k = 0; k < num_points; k++, at += bf_size)
              {
                const El::BigFloat &x = points[k];
                const El::BigFloat &scale = scalings[k];
                const El::BigFloat value = -scale * poly(x);
                value.Serialize(out.data() + at);
              }
          }
    }
  send_bytes(out, owner, comm);
}

void help_sample_constraints(const El::mpi::Comm &comm, const int owner)
{
  std::vector<El::BigFloat> constants;
  El::Matrix<El::BigFloat> matrix;
  sample_constraints(nullptr, comm, owner, constants, matrix);
}

Dual_Constraint_Group::Dual_Constraint_Group(
  const size_t &Block_index, const Polynomial_Vector_Matrix &m,
  const size_t num_nodes_at_infinity, const El::mpi::Comm &sampling_comm)
    : block_index(Block_index),
      dim(m.polynomials.Height()),
      num_points(m.sample_points.size())
{
  ASSERT_EQUAL(m.polynomials.Height(), m.polynomials.Width());
  sample_constraints(&m, sampling_comm, sampling_comm.Rank(),
                     constraint_constants, constraint_matrix);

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

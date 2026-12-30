#include "sample_constraints.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "Normalized_Polynomials.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/sdpb_util/Byte_Buffer.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/parallel_for_ranges.hxx"

#include <algorithm>
#include <utility>

namespace Sdpb
{
namespace
{
struct Sampling_Grid
{
  // Chebyshev arguments have already been mapped to [-1,1].
  std::vector<BigFloat> points, scalings;
  Polynomial_Basis basis = Polynomial_Basis::monomial;

  [[nodiscard]] size_t size() const { return points.size(); }
  // An entry of c, and of B, at point k
  [[nodiscard]] BigFloat constant(const Polynomial &p, const size_t k) const
  {
    return scalings.at(k) * evaluate_polynomial(p, basis, points.at(k));
  }
  [[nodiscard]] BigFloat coefficient(const Polynomial &p, const size_t k) const
  {
    return -scalings.at(k) * evaluate_polynomial(p, basis, points.at(k));
  }
};

// The sampling shared among ranks. The owner gives each helper some of the
// columns of B, and sends it their polynomials in pieces of a few columns.
// The helper answers each piece with the samples. A helper has at most one
// piece at a time, so it can always send its answer.
//
// A piece: for each of its columns and each pair, the coefficients (none for
// a segment that is not stored). An answer: the samples of the segments that
// are stored, in the same order.
constexpr int piece_tag = 1369, answer_tag = 1370;
// A piece and its answer have about this size at most, or one column
constexpr size_t piece_bytes = 1 << 20;

void send(const Byte_Writer &message, const int rank, const int tag,
          const mpi::Comm &comm)
{
  MPI_Send(message.bytes().data(), message.size(), MPI_CHAR, rank, tag,
           comm.comm);
}

struct Received
{
  int source;
  std::vector<char> bytes;
};
// The next message from rank source, or from any with MPI_ANY_SOURCE
Received receive(const int source, const int tag, const mpi::Comm &comm)
{
  MPI_Status status;
  MPI_Probe(source, tag, comm.comm, &status);
  int size;
  MPI_Get_count(&status, MPI_CHAR, &size);
  Received result{status.MPI_SOURCE, std::vector<char>(size)};
  MPI_Recv(result.bytes.data(), size, MPI_CHAR, result.source, tag, comm.comm,
           MPI_STATUS_IGNORE);
  return result;
}

// What every helper must know: the grid, and each rank's columns of B.
// Share s belongs to rank (owner + s) mod comm.Size() and has the columns
// [first_columns[s], first_columns[s + 1]).
struct Sampling_Plan
{
  Sampling_Grid grid;
  std::vector<size_t> first_columns;
  size_t num_pairs = 0;
};

void broadcast(Sampling_Plan &plan, const int owner, const mpi::Comm &comm)
{
  Byte_Writer writer;
  if(comm.Rank() == owner)
    {
      writer.put(plan.grid.basis);
      writer.put(plan.grid.points);
      writer.put(plan.grid.scalings);
      writer.put(plan.first_columns);
      writer.put(plan.num_pairs);
    }
  int size = writer.size();
  MPI_Bcast(&size, 1, MPI_INT, owner, comm.comm);
  std::vector<char> bytes = writer.bytes();
  bytes.resize(size);
  MPI_Bcast(bytes.data(), size, MPI_CHAR, owner, comm.comm);
  if(comm.Rank() != owner)
    {
      Byte_Reader reader(bytes);
      reader.get(plan.grid.basis);
      reader.get(plan.grid.points);
      reader.get(plan.grid.scalings);
      reader.get(plan.first_columns);
      reader.get(plan.num_pairs);
    }
}

// Consecutive columns for each share, with about the same number of
// coefficients: the time of their evaluation is proportional to it.
std::vector<size_t> divide_columns(const Normalized_Polynomials &polynomials,
                                   const size_t num_shares)
{
  const size_t num_columns = polynomials.vector_dim() - 1;
  std::vector<double> costs(num_columns, 0);
  double total = 0;
  for(size_t column = 0; column < num_columns; ++column)
    {
      for_each_pair(polynomials.dim(), [&](const size_t r, const size_t c) {
        costs[column] += polynomials.size(r, c, column + 1);
      });
      total += costs[column];
    }
  std::vector<size_t> first_columns{0};
  size_t column = 0;
  double before = 0;
  for(size_t share = 1; share < num_shares; ++share)
    {
      while(column < num_columns && before < total * share / num_shares)
        before += costs[column++];
      first_columns.push_back(column);
    }
  first_columns.push_back(num_columns);
  return first_columns;
}

// The owner's side: gives the helpers their pieces, and takes the answers
class Helpers
{
public:
  Helpers(const Normalized_Polynomials &polynomials, const Sampling_Plan &plan,
          const mpi::Comm &comm, Constraint_Matrix &B)
      : polynomials(polynomials),
        plan(plan),
        comm(comm),
        B(B),
        next_column(plan.first_columns.begin(), plan.first_columns.end() - 1),
        piece_begin(next_column)
  {
    for(int share = 1; share < comm.Size(); ++share)
      send_piece(share);
  }

  // Put the samples of all their columns in B
  void finish()
  {
    while(num_working > 0)
      {
        const auto answer = receive(MPI_ANY_SOURCE, answer_tag, comm);
        --num_working;
        const int share
          = (answer.source - comm.Rank() + comm.Size()) % comm.Size();
        store(share, answer.bytes);
        send_piece(share);
      }
  }

private:
  const Normalized_Polynomials &polynomials;
  const Sampling_Plan &plan;
  const mpi::Comm &comm;
  Constraint_Matrix &B;
  // For each share, the first column not sent yet, and where the last piece
  // sent begins
  std::vector<size_t> next_column, piece_begin;
  int num_working = 0;

  [[nodiscard]] size_t number_bytes() const
  {
    return BigFloat().SerializedSize();
  }
  // Of a column: the larger of its coefficients and its samples
  [[nodiscard]] size_t column_bytes(const size_t column) const
  {
    size_t num_coefficients = 0;
    for_each_pair(polynomials.dim(), [&](const size_t r, const size_t c) {
      num_coefficients += polynomials.size(r, c, column + 1);
    });
    return std::max(num_coefficients, B.Height()) * number_bytes();
  }

  // The next piece of a share, if there is one
  void send_piece(const int share)
  {
    const size_t end = plan.first_columns.at(share + 1);
    size_t &column = next_column.at(share);
    piece_begin.at(share) = column;
    if(column == end)
      return;
    Byte_Writer piece;
    Polynomial scratch;
    const std::vector<BigFloat> none;
    size_t bytes = 0;
    do
      {
        for_each_pair(polynomials.dim(), [&](const size_t r, const size_t c) {
          piece.put(
            B.segment(pair_index(r, c), column) == nullptr
              ? none
              : polynomials.get(r, c, column + 1, scratch).coefficients);
        });
        bytes += column_bytes(column);
        ++column;
    } while(column < end && bytes + column_bytes(column) <= piece_bytes);
    send(piece, (comm.Rank() + share) % comm.Size(), piece_tag, comm);
    ++num_working;
  }

  void store(const int share, const std::vector<char> &answer)
  {
    Byte_Reader reader(answer);
    for(size_t column = piece_begin.at(share); column < next_column.at(share);
        ++column)
      for(size_t pair = 0; pair < plan.num_pairs; ++pair)
        if(auto *samples = B.segment(pair, column))
          for(size_t k = 0; k < plan.grid.size(); ++k)
            reader.get(samples[k]);
    SDPB_ASSERT(reader.at_end());
  }
};

void sample_polynomials(const Normalized_Polynomials &polynomials,
                        const Sampling_Grid &grid, const mpi::Comm &comm,
                        Dual_Constraint_Group &group)
{
  const size_t dim = polynomials.dim();
  const auto pairs = matrix_pairs(dim);
  group.constraint_matrix = Constraint_Matrix(
    grid.size(), pairs.size(), polynomials.vector_dim() - 1,
    [&](const size_t pair, const size_t column) {
      const auto &[r, c] = pairs.at(pair);
      return !polynomials.is_zero(r, c, column + 1);
    });
  group.constraint_constants.resize(grid.size() * pairs.size());

  Sampling_Plan plan{grid, divide_columns(polynomials, comm.Size()),
                     pairs.size()};
  if(comm.Size() > 1)
    broadcast(plan, comm.Rank(), comm);
  Helpers helpers(polynomials, plan, comm, group.constraint_matrix);

  // c, and this rank's own columns of B
  Polynomial scratch;
  for_each_pair(dim, [&](const size_t r, const size_t c) {
    const size_t pair = pair_index(r, c);
    const auto &constant = polynomials.get(r, c, 0, scratch);
    for(size_t k = 0; k < grid.size(); ++k)
      group.constraint_constants.at(pair * grid.size() + k)
        = grid.constant(constant, k);
    parallel_for(plan.first_columns.at(1), [&](const size_t column) {
      auto *samples = group.constraint_matrix.segment(pair, column);
      if(samples == nullptr)
        return;
      Polynomial column_scratch;
      const auto &p = polynomials.get(r, c, column + 1, column_scratch);
      for(size_t k = 0; k < grid.size(); ++k)
        samples[k] = grid.coefficient(p, k);
    });
  });
  helpers.finish();
}

// The same for a block given by the values v_n(x_k) of its polynomials, an
// empty v_n for one that is identically zero. The values are solved for the
// normalization point by point.
class Normalized_Values
{
public:
  Normalized_Values(const Sampled_Vector &values,
                    const std::vector<BigFloat> *normalization)
      : values(values), normalization(normalization)
  {
    if(normalization == nullptr)
      return;
    SDPB_ASSERT_EQUAL(values.size(), normalization->size());
    max_index = max_normalization_index(*normalization);
    const BigFloat inverse = 1 / normalization->at(max_index);
    for(const auto &value : values.at(max_index))
      normalized_constant.push_back(value * inverse);
  }

  // v'_0
  [[nodiscard]] const std::vector<BigFloat> &constant() const
  {
    return normalization == nullptr ? values.at(0) : normalized_constant;
  }
  // v'_n for n > 0: whether it is identically zero, and its value at point k
  [[nodiscard]] bool is_zero(const size_t n) const
  {
    return input(n).empty() && !subtracts_constant(n);
  }
  [[nodiscard]] BigFloat value(const size_t n, const size_t k) const
  {
    const auto &v = input(n);
    BigFloat result = v.empty() ? BigFloat(0) : v.at(k);
    if(subtracts_constant(n))
      result -= normalization->at(input_index(n)) * constant().at(k);
    return result;
  }

private:
  const Sampled_Vector &values;
  const std::vector<BigFloat> *normalization;
  size_t max_index = 0;
  std::vector<BigFloat> normalized_constant;

  [[nodiscard]] size_t input_index(const size_t n) const
  {
    return normalization != nullptr && n - 1 < max_index ? n - 1 : n;
  }
  [[nodiscard]] const std::vector<BigFloat> &input(const size_t n) const
  {
    return values.at(input_index(n));
  }
  [[nodiscard]] bool subtracts_constant(const size_t n) const
  {
    return normalization != nullptr && !constant().empty()
           && normalization->at(input_index(n)) != BigFloat(0);
  }
};

void sample_values(const Simple_Matrix<Sampled_Vector> &values,
                   const std::vector<BigFloat> *normalization,
                   const std::vector<BigFloat> &scalings,
                   const size_t num_threads, Dual_Constraint_Group &group)
{
  std::vector<Normalized_Values> pairs;
  for_each_pair(values.Height(), [&](const size_t r, const size_t c) {
    pairs.emplace_back(values(r, c), normalization);
  });
  const size_t num_points = scalings.size(), width = values(0, 0).size() - 1;
  group.constraint_matrix
    = Constraint_Matrix(num_points, pairs.size(), width,
                        [&](const size_t pair, const size_t column) {
                          return !pairs.at(pair).is_zero(column + 1);
                        });
  group.constraint_constants.assign(num_points * pairs.size(), BigFloat(0));
  for(size_t pair = 0; pair < pairs.size(); ++pair)
    {
      const auto &constant = pairs.at(pair).constant();
      for(size_t k = 0; k < constant.size(); ++k)
        group.constraint_constants.at(pair * num_points + k)
          = scalings.at(k) * constant[k];
      parallel_for_ranges(
        width, num_threads, [&](const size_t begin, const size_t end) {
          for(size_t column = begin; column < end; ++column)
            if(auto *samples = group.constraint_matrix.segment(pair, column))
              for(size_t k = 0; k < num_points; ++k)
                samples[k]
                  = -scalings.at(k) * pairs.at(pair).value(column + 1, k);
        });
    }
}
}

void sample_constraints(const Polynomial_Vector_Matrix &m,
                        const std::vector<BigFloat> *normalization,
                        const mpi::Comm &comm, const size_t num_threads,
                        Dual_Constraint_Group &group)
{
  if(m.is_sampled())
    {
      SDPB_ASSERT_EQUAL(comm.Size(), 1);
      sample_values(m.sampled_values.value(), normalization, m.sample_scalings,
                    num_threads, group);
    }
  else
    {
      Sampling_Grid grid{m.sample_points, m.sample_scalings};
      if(m.interval
         && m.interval->polynomial_basis() == Polynomial_Basis::chebyshev)
        {
          grid.basis = Polynomial_Basis::chebyshev;
          for(auto &x : grid.points)
            x = m.interval->coordinate(x);
        }
      sample_polynomials(Normalized_Polynomials(m, normalization), grid, comm,
                         group);
    }
}

void help_sample_constraints(const mpi::Comm &comm, const int owner)
{
  Sampling_Plan plan;
  broadcast(plan, owner, comm);
  const int share = (comm.Rank() - owner + comm.Size()) % comm.Size();
  size_t column = plan.first_columns.at(share);
  while(column < plan.first_columns.at(share + 1))
    {
      const auto piece = receive(owner, piece_tag, comm);
      Byte_Reader reader(piece.bytes);
      Byte_Writer answer;
      Polynomial p;
      for(; !reader.at_end(); ++column)
        for(size_t pair = 0; pair < plan.num_pairs; ++pair)
          {
            reader.get(p.coefficients);
            if(p.coefficients.empty())
              continue;
            for(size_t k = 0; k < plan.grid.size(); ++k)
              answer.put(plan.grid.coefficient(p, k));
          }
      send(answer, owner, answer_tag, comm);
    }
}
}

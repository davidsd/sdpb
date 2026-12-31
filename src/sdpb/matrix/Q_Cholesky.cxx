#include "Q_Cholesky.hxx"
#include "Not_Positive_Definite.hxx"
#include "P_Column_Reader.hxx"

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"
#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/q/Q_System.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <climits>

namespace Sdpb
{
namespace
{
// Reject a negative number (local error) or disagreement, e.g. before a size is
// used as a message count. One reduction gives min and max.
void require_same_on_all_processes(MPI_Comm comm, int n, const char *message)
{
  int bounds[] = {n, -n};
  MPI_Allreduce(MPI_IN_PLACE, bounds, 2, MPI_INT, MPI_MIN, comm);
  SDPB_ASSERT(bounds[0] >= 0 && bounds[0] == -bounds[1], message);
}
}

// Choose the width once. The solver only sees the operations on Q.
struct Q_Cholesky::Abstract_System
{
  virtual ~Abstract_System() = default;
  virtual void syrk(const std::vector<Staircase_Matrix> &P_blocks,
                    std::optional<int64_t> bits)
    = 0;
  virtual void
  syrk_by_columns(const std::vector<int64_t> &heights,
                  const P_Memory_Limits &limits, const Fill_Columns &fill,
                  const std::optional<int64_t> bits)
    = 0;
  virtual void
  set_upper(Matrix &local_Q, int64_t columns_per_range, const Fill_Upper &fill,
            const std::optional<int64_t> bits)
    = 0;
  [[nodiscard]] virtual bool cholesky() = 0;
  // In place, see Q_Cholesky::solve()
  virtual BigFloat solve(Matrix &dy) const = 0;
  [[nodiscard]] virtual BigFloat condition_number() const = 0;
  [[nodiscard]] virtual int64_t num_bits() const = 0;
  [[nodiscard]] virtual int64_t lost_bits() const = 0;
};

template <int L> struct Q_Cholesky::System final : Q_Cholesky::Abstract_System
{
  kernels::Q_System<L> Q;

  System(const int N, const mpi::Comm &comm) : Q(comm.comm, N) {}

  // All three ways of forming Q require the same width on every process.
  [[nodiscard]] int product_bits(const std::optional<int64_t> bits) const
  {
    constexpr int max_bits = kernels::Q_System<L>::max_bits;
    const int num_bits = int(std::clamp<int64_t>(
      bits.value_or(max_bits), kernels::digit_bits, max_bits));
    require_same_on_all_processes(
      Q.comm(), num_bits, "Q needs the same number of bits on all processes");
    return num_bits;
  }

  void syrk(const std::vector<Staircase_Matrix> &P_blocks,
            const std::optional<int64_t> bits) override
  {
    Q.clear();
    bool valid = true;
    for(const auto &P : P_blocks)
      valid &= P.Width() == Q.order() && P.entries.num_words() == L;
    SDPB_ASSERT(mpi::AllReduce(int(valid), mpi::MIN, Q.comm()),
                "Incompatible block of P for Q");
    std::vector<kernels::P_Block<L>> blocks;
    blocks.reserve(P_blocks.size());
    for(const auto &P : P_blocks)
      blocks.push_back(P.view<L>());
    Q.syrk(blocks, product_bits(bits));
  }

  void syrk_by_columns(const std::vector<int64_t> &heights,
                       const P_Memory_Limits &limits, const Fill_Columns &fill,
                       const std::optional<int64_t> bits) override
  {
    Q.clear();
    const int N = Q.order();
    bool valid = heights.size() <= INT_MAX && fill
                 && limits.columns_per_range > 0
                 && words_for_precision(gmp::Precision()) == L;
    int64_t local_rows = 0;
    for(const auto h : heights)
      {
        valid &= h > 0 && h <= INT_MAX;
        if(valid)
          local_rows += h;
      }
    // The fixed-point sum of squared norms uses 30 fractional bits.
    SDPB_ASSERT(mpi::AllReduce(int(valid && local_rows <= UINT32_MAX),
                               mpi::MIN, Q.comm()),
                "Invalid sizes of the blocks of P");
    SDPB_ASSERT(mpi::AllReduce(local_rows, mpi::SUM, Q.comm()) <= UINT32_MAX,
                "P has too many rows");
    const int width = mpi::AllReduce(
      int(std::min<int64_t>(limits.columns_per_range, N)), mpi::MIN, Q.comm());
    P_Column_Reader<L> reader(heights, N, width, limits.kept_bytes, fill);
    Q.syrk_by_columns(
      int(heights.size()), width,
      [&](const size_t b, const int first, const std::optional<int> second) {
        return second ? reader.with_right_range(b, first, *second)
                      : reader.left_range(b, first);
      },
      product_bits(bits));
  }

  void
  set_upper(Matrix &local_Q, const int64_t columns_per_range,
            const Fill_Upper &fill, const std::optional<int64_t> bits) override
  {
    Q.clear();
    const auto N = Q.order();
    const int requested = int(std::clamp<int64_t>(columns_per_range, 0, N));
    const int common = mpi::AllReduce(requested, mpi::MIN, Q.comm());
    SDPB_ASSERT(common > 0, "Q needs a positive number of columns");
    // Take the fewest ranges that fit. Balance their widths to avoid
    // reserving almost a full matrix when just two ranges are needed.
    const int tile = kernels::default_tile_size;
    const int tiles = 1 + (N - 1) / tile;
    const int ranges
      = common == N ? 1 : 1 + (tiles - 1) / std::max(1, common / tile);
    const int width = ranges == 1 ? N : (1 + (tiles - 1) / ranges) * tile;
    if(fill)
      local_Q = Matrix(N, width);
    const bool valid = local_Q.Height() == N && local_Q.num_words() == L
                       && (fill || (common == N && local_Q.Width() == N));
    SDPB_ASSERT(mpi::AllReduce(int(valid), mpi::MIN, Q.comm()),
                "Incompatible matrix for Q");
    const auto read = [&](const int first, const int count) {
      auto columns = View(local_Q, 0, 0, first + count, count);
      if(fill)
        fill(columns);
      return kernels::Matrix_Access::write<L>(columns);
    };
    if(!Q.set_upper(width, read, product_bits(bits)))
      throw Not_Positive_Definite(
        "The matrix has an entry that is too large for a "
        "positive definite matrix");
  }

  [[nodiscard]] bool cholesky() override { return Q.cholesky(); }

  BigFloat solve(Matrix &dy) const override
  {
    const bool valid = dy.Height() == Q.order() && dy.num_words() == L;
    require_same_on_all_processes(Q.comm(), valid ? int(dy.Width()) : -1,
                                  "Incompatible right-hand sides for Q");
    return kernels::to_BigFloat(Q.solve(kernels::Matrix_Access::write<L>(dy)));
  }

  [[nodiscard]] BigFloat condition_number() const override
  {
    return kernels::to_BigFloat(Q.condition_number());
  }
  [[nodiscard]] int64_t num_bits() const override { return Q.num_bits(); }
  [[nodiscard]] int64_t lost_bits() const override { return Q.lost_bits(); }
};

Q_Cholesky::Q_Cholesky(const int64_t N, const mpi::Comm &comm) : height(N)
{
  require_same_on_all_processes(comm.comm, N > 0 && N <= INT_MAX ? int(N) : -1,
                                "Invalid or inconsistent order of Q");
  const auto bits = gmp::Precision();
  require_same_on_all_processes(comm.comm, bits <= INT_MAX ? int(bits) : -1,
                                "Inconsistent precision for Q");
  with_words(words_for_precision(gmp::Precision()), [&](auto words) {
    system = std::make_unique<System<decltype(words)::value>>(int(N), comm);
  });
}

Q_Cholesky::~Q_Cholesky() = default;

void Q_Cholesky::syrk(const std::vector<Staircase_Matrix> &P_blocks,
                      const std::optional<int64_t> bits)
{
  system->syrk(P_blocks, bits);
}

void Q_Cholesky::syrk_by_columns(const std::vector<int64_t> &heights,
                                 const P_Memory_Limits &limits,
                                 const Fill_Columns &fill,
                                 const std::optional<int64_t> bits)
{
  system->syrk_by_columns(heights, limits, fill, bits);
}

void Q_Cholesky::set_upper(Matrix local_Q, const std::optional<int64_t> bits)
{
  system->set_upper(local_Q, height, {}, bits);
}

void Q_Cholesky::set_upper_by_columns(const int64_t columns_per_range,
                                      const Fill_Upper &fill,
                                      const std::optional<int64_t> bits)
{
  Matrix local_Q;
  system->set_upper(local_Q, columns_per_range, fill, bits);
}

void Q_Cholesky::cholesky()
{
  if(!system->cholesky())
    throw Not_Positive_Definite(
      "The matrix is not positive definite at this precision");
}

Matrix Q_Cholesky::solve(const Matrix &local_contribution) const
{
  Matrix result(local_contribution);
  system->solve(result);
  return result;
}

BigFloat Q_Cholesky::solve_and_measure_squared_Q_norm(Matrix &rhs) const
{
  return system->solve(rhs);
}

BigFloat Q_Cholesky::condition_number() const
{
  return system->condition_number();
}
int64_t Q_Cholesky::num_bits() const
{
  return system->num_bits();
}
int64_t Q_Cholesky::lost_bits() const
{
  return system->lost_bits();
}
}

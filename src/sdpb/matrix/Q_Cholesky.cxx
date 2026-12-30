#include "Q_Cholesky.hxx"
#include "Not_Positive_Definite.hxx"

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
  virtual void syrk(const std::vector<Staircase_Matrix> &P_blocks) = 0;
  [[nodiscard]] virtual bool cholesky() = 0;
  // In place, see Q_Cholesky::solve()
  virtual void solve(Matrix &dy) const = 0;
  [[nodiscard]] virtual BigFloat condition_number() const = 0;
};

template <int L> struct Q_Cholesky::System final : Q_Cholesky::Abstract_System
{
  kernels::Q_System<L> Q;

  System(const int N, const mpi::Comm &comm) : Q(comm.comm, N) {}

  void syrk(const std::vector<Staircase_Matrix> &P_blocks) override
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
    Q.syrk(blocks);
  }

  [[nodiscard]] bool cholesky() override { return Q.cholesky(); }

  void solve(Matrix &dy) const override
  {
    const bool valid = dy.Height() == Q.order() && dy.num_words() == L;
    require_same_on_all_processes(Q.comm(), valid ? int(dy.Width()) : -1,
                                  "Incompatible right-hand sides for Q");
    Q.solve(kernels::Matrix_Access::write<L>(dy));
  }

  [[nodiscard]] BigFloat condition_number() const override
  {
    return kernels::to_BigFloat(Q.condition_number());
  }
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

void Q_Cholesky::syrk(const std::vector<Staircase_Matrix> &P_blocks)
{
  system->syrk(P_blocks);
}

void Q_Cholesky::cholesky()
{
  if(!system->cholesky())
    throw Not_Positive_Definite(
      "Q is not positive definite at this precision");
}

Matrix Q_Cholesky::solve(const Matrix &local_contribution) const
{
  Matrix result(local_contribution);
  system->solve(result);
  return result;
}

BigFloat Q_Cholesky::condition_number() const
{
  return system->condition_number();
}
}

#include "compute_S.hxx"
#include "sdpb/matrix/parallel_for.hxx"

namespace Sdpb::Sdpa
{
namespace
{
void compute_S_from_P(
  const std::vector<std::vector<Constraint_Matrix>> &blocks_F,
  const Block_Diagonal_Cholesky &X_cholesky,
  const Block_Diagonal_Cholesky &Y_cholesky,
  const Q_Cholesky::P_Memory_Limits &limits, Q_Cholesky &S, Timers &timers,
  const std::optional<int64_t> bits)
{
  std::vector<int64_t> heights;
  for(const auto &factor : Y_cholesky.blocks)
    {
      const auto n = factor.get_L().Height();
      heights.push_back(n * n);
    }
  S.syrk_by_columns(
    heights, limits,
    [&](const size_t b, const int64_t first, Matrix_View P) {
      Scoped_Timer fill_timer(timers, "initialize_P");
      const auto &L_Y = Y_cholesky.blocks.at(b).get_L();
      const auto n = L_Y.Height();
      const auto &constraints = blocks_F.at(b);
      // Workers write distinct columns of P.
      parallel_for(P.Width(), [&](const size_t k) {
        const auto &F = constraints.at(first + k);
        if(F.empty())
          {
            Zero(View(P, 0, k, P.Height(), 1));
            return;
          }
        const auto G = initialize_P_column(X_cholesky.blocks.at(b), F, L_Y);
        for(int64_t j = 0; j < n; ++j)
          Copy(LockedView(G, 0, j, n, 1), View(P, n * j, k, n, 1));
      });
    },
    bits);
}

// Prepare a shared block once, before the local sums for any range.
// Only the assisting processes need a new factor of X.
struct Shared_Traces
{
  Work_Share share;
  Matrix Y;
  std::optional<Cholesky_Factor> factor;

  Shared_Traces(const Block_Sharers &sharers, const Block_Diagonal_Matrix &X,
                const Block_Diagonal_Matrix &blocks_Y)
      : share{size_t(sharers.processes.Rank()),
              size_t(sharers.processes.Size())}
  {
    Matrix X_b;
    if(share.index == 0)
      {
        X_b = X.blocks.at(0);
        Y = blocks_Y.blocks.at(0);
      }
    Broadcast(X_b, 0, sharers.processes);
    Broadcast(Y, 0, sharers.processes);
    if(share.index != 0)
      factor.emplace(X_b, Cholesky_Factor::Prepare::solves_and_step_length);
  }
};
}

// Both ways compute the products of F with L_Y or Y and the solves with L_X or
// X, in the same time. They differ in the terms of P^T P and those of the
// traces, and in the time to add the results of a block to S.
bool prefer_nonzeros_of_F(
  const std::vector<std::vector<Constraint_Matrix>> &blocks_F,
  const Block_Diagonal_Matrix &Y)
{
  // Measured with 64 threads: the time of a term, and that of a pair of
  // variables for each block, in units of the time of a term of P^T P
  struct Price
  {
    double term, pair;
  };
  constexpr Price price_from_P{1, 300}, price_from_nonzeros{1.5, 120};
  double time_from_P = 0, time_from_nonzeros = 0;
  for(size_t b = 0; b < blocks_F.size(); ++b)
    {
      const double n = Y.blocks.at(b).Height();
      // The variables that the block depends on
      const auto order = sparsest_first(blocks_F.at(b));
      const double num_pairs = order.size() * (order.size() + 1) / 2.0;
      double terms_of_traces = 0;
      for(size_t p = 0; p < order.size(); ++p)
        terms_of_traces += double(blocks_F.at(b).at(order.at(p)).size())
                           * double(order.size() - p);
      time_from_P
        += num_pairs * (price_from_P.pair + price_from_P.term * n * n);
      time_from_nonzeros += num_pairs * price_from_nonzeros.pair
                            + price_from_nonzeros.term * terms_of_traces;
    }
  time_from_P = mpi::AllReduce(time_from_P, mpi::SUM, mpi::COMM_WORLD);
  time_from_nonzeros
    = mpi::AllReduce(time_from_nonzeros, mpi::SUM, mpi::COMM_WORLD);
  return time_from_nonzeros < time_from_P;
}

int64_t
compute_S(const std::vector<std::vector<Constraint_Matrix>> &blocks_F,
          const std::optional<Block_Sharers> &sharers,
          const Block_Diagonal_Matrix &X, const Block_Diagonal_Matrix &Y,
          const Block_Diagonal_Cholesky &X_cholesky,
          const Block_Diagonal_Cholesky &Y_cholesky, const S_Method &s_method,
          Q_Cholesky &S, Timers &timers,
          const std::optional<Schur_Precision> &precision)
{
  Scoped_Timer compute_S_timer(timers, "compute_S");
  const auto factor_bits
    = precision ? std::optional(precision->factor_bits) : std::nullopt;
  if(const auto *limits = std::get_if<Q_Cholesky::P_Memory_Limits>(&s_method))
    {
      compute_S_from_P(blocks_F, X_cholesky, Y_cholesky, *limits, S, timers,
                       factor_bits);
      return 0;
    }
  const auto trace_bits
    = precision ? std::optional(precision->trace_bits) : std::nullopt;
  std::optional<Shared_Traces> shared;
  if(sharers)
    {
      SDPB_ASSERT_EQUAL(blocks_F.size(),
                        size_t(sharers->processes.Rank() == 0));
      shared.emplace(*sharers, X, Y);
    }
  int64_t loss = 0;
  std::optional<Scoped_Timer> set_timer;
  const auto fill = [&](Matrix_View local_S) {
    set_timer.reset();
    Zero(local_S);
    if(shared && shared->factor)
      loss = std::max(loss, shared->factor->add_traces_and_estimate_lost_bits(
                              sharers->shared_block_F.value(), shared->Y,
                              local_S, shared->share, trace_bits));
    const auto share = shared ? shared->share : Work_Share{0, 1};
    for(size_t b = 0; b < Y.blocks.size(); ++b)
      loss = std::max(
        loss, X_cholesky.blocks.at(b).add_traces_and_estimate_lost_bits(
                blocks_F.at(b), Y.blocks.at(b), local_S, share, trace_bits));
    set_timer.emplace(timers, "set_S");
  };
  S.set_upper_by_columns(
    std::get<From_Nonzeros_Of_F>(s_method).columns_per_range, fill,
    factor_bits);
  return loss;
}
}

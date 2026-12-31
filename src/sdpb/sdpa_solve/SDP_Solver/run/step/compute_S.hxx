#pragma once

#include "sdpb/sdpa_solve/SDP_Solver.hxx"

namespace Sdpb::Sdpa
{
// Whether From_Nonzeros_Of_F takes less time. blocks_F: see SDP::sdp_blocks_F.
// Collective, with the same result on every process.
[[nodiscard]] bool prefer_nonzeros_of_F(
  const std::vector<std::vector<Constraint_Matrix>> &blocks_F,
  const Block_Diagonal_Matrix &Y);

// The processes that form the part of a block together, and its F on those that
// don't own it. Process 0 of the group owns the block, and no other.
struct Block_Sharers
{
  mpi::Comm processes;
  const std::optional<std::vector<Constraint_Matrix>> &shared_block_F;
};

// Bits of S relative to sqrt(S_pp S_qq) for the factorization, and of
// the scaled matrices in the traces. Without a request use all digits.
struct Schur_Precision
{
  int64_t factor_bits, trace_bits;
};

// Collective. Form S one block at a time, as indicated by s_method.
// Only From_Nonzeros_Of_F shares blocks. The function throws
// Not_Positive_Definite if an entry shows that S isn't positive definite.
// Return the largest loss in the traces on this process, in bits.
// From P the product already scales by column norms, so the loss is zero.
int64_t
compute_S(const std::vector<std::vector<Constraint_Matrix>> &blocks_F,
          const std::optional<Block_Sharers> &sharers,
          const Block_Diagonal_Matrix &X, const Block_Diagonal_Matrix &Y,
          const Block_Diagonal_Cholesky &X_cholesky,
          const Block_Diagonal_Cholesky &Y_cholesky, const S_Method &s_method,
          Q_Cholesky &S, Timers &timers,
          const std::optional<Schur_Precision> &precision = std::nullopt);
}

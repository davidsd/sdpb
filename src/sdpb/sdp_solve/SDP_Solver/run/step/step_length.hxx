#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Abstract_Block_Diagonal_Matrix.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <optional>

namespace Sdpb
{
// Cholesky_Factor::step_limiting_eigenvalue() for all blocks together.
// Collective.
template <class Derived>
std::optional<BigFloat>
step_limiting_eigenvalue(const Block_Diagonal_Cholesky &MCholesky,
                         const Abstract_Block_Diagonal_Matrix<Derived> &M,
                         const Abstract_Block_Diagonal_Matrix<Derived> &dM,
                         const BigFloat &gamma)
{
  SDPB_ASSERT_EQUAL(MCholesky.blocks.size(), M.blocks.size());
  SDPB_ASSERT_EQUAL(MCholesky.blocks.size(), dM.blocks.size());

  std::vector<std::optional<BigFloat>> of_block(dM.blocks.size());
  parallel_for(dM.blocks.size(), [&](const size_t b) {
    of_block[b] = MCholesky.blocks[b].step_limiting_eigenvalue(
      M.blocks[b], dM.blocks[b], gamma);
  });
  // Those that limit the step are negative, so 0 stands for none
  BigFloat lambda(0);
  for(const auto &value : of_block)
    if(value)
      lambda = Min(lambda, *value);
  lambda = mpi::AllReduce(lambda, mpi::MIN, mpi::COMM_WORLD);
  if(lambda == BigFloat(0))
    return std::nullopt;
  return lambda;
}

// min(gamma \alpha(M, dM), 1), where \alpha(M, dM) denotes the
// largest positive real number such that M + \alpha dM is positive
// semidefinite.
//
// \alpha(M, dM) is computed with a Cholesky decomposition M = L L^T.
// M + \alpha dM is positive semidefinite if and only if
// 1 + \alpha L^{-1} dM L^{-T} is.  The correct \alpha is then -1/lambda,
// where lambda is the smallest eigenvalue of L^{-1} dM L^{-T}, if that is
// negative. Otherwise there is no largest \alpha.
//
// Inputs:
// - MCholesky = L, the Cholesky decomposition of M
// - M and dM, Block_Diagonal_Matrices with the same structure
// Output:
// - min(\gamma \alpha(M, dM), 1) (returned)
//
// Collective.
template <class Derived>
BigFloat step_length(const Block_Diagonal_Cholesky &MCholesky,
                     const Abstract_Block_Diagonal_Matrix<Derived> &M,
                     const Abstract_Block_Diagonal_Matrix<Derived> &dM,
                     const BigFloat &gamma, const std::string &timer_name,
                     Timers &timers)
{
  Scoped_Timer step_length_timer(timers, timer_name);
  const auto lambda = step_limiting_eigenvalue(MCholesky, M, dM, gamma);
  if(!lambda)
    return 1;
  // --stepLengthReduction is read before SDPB sets the precision, so gamma and
  // the quotient have only 64 bits. That is accurate enough for a length, but
  // products of lengths are compared, and must not be rounded to 64 bits.
  return BigFloat(-gamma / *lambda, gmp::Precision());
}
}

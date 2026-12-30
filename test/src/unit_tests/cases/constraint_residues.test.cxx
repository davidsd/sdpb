#include "sdpb/sdp_solve/SDP_Solver/run/compute_residues_and_errors.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/constraint_matrix_weighted_sum.hxx"

#include <catch2/catch_amalgamated.hpp>

namespace Sdpb
{
TEST_CASE("Rows of a symmetric block in SDP order", "[residues]")
{
  using Pair = std::pair<size_t, size_t>;
  const std::vector<Pair> expected{{0, 0}, {0, 1}, {1, 1},
                                   {0, 2}, {1, 2}, {2, 2}};
  REQUIRE(matrix_pairs(0).empty());
  REQUIRE(matrix_pairs(3) == expected);
  for(size_t i = 0; i < expected.size(); ++i)
    REQUIRE(pair_index(expected.at(i).first, expected.at(i).second) == i);
}

TEST_CASE("Constraint sums at widely separated sample scales", "[residues]")
{
  const auto info = Block_Info::create({2}, {3}, 1, Verbosity::none);
  const auto &indices = info.block_indices;
  Block_Vector x(info.schur_block_sizes(), indices);
  Paired_Block_Diagonal_Matrix X(info.psd_matrix_block_sizes(), indices);
  std::vector<Matrix> bases;
  BigFloat t(1);
  t.gmp_float <<= 4096;
  x.set_zero();
  X.set_zero();
  if(!indices.empty())
    {
      bases.emplace_back(2, 3);
      bases.emplace_back(1, 3);
      for(auto &basis : bases)
        Zero(basis);
      // At the first two points q = (t,0) and (1/t,0). With
      // weights 2/t^2 and 4 t^2, the (0,1) block gets (2+4)/2.
      auto &even = bases.at(0);
      even.Set(0, 0, t);
      even.Set(0, 1, BigFloat(1) / t);
      x.blocks.at(0).Set(3, 0, BigFloat(2) / (t * t));
      x.blocks.at(0).Set(4, 0, 4 * t * t);
      X.blocks.at(0).Set(0, 2, 3);
      X.blocks.at(0).Set(2, 0, 3);
    }
  Paired_Block_Diagonal_Matrix sum(info.psd_matrix_block_sizes(), indices);
  constraint_matrix_weighted_sum(info, bases, x, sum);
  sum -= X;
  REQUIRE(sum.max_abs() < limits::Epsilon<BigFloat>());
  REQUIRE_THROWS(compute_primal_residues_by_terms(info, bases, x, X, X));
}

TEST_CASE("A unit residual hidden by the scale of a product", "[residues]")
{
  const auto info = Block_Info::create({2}, {3}, 1, Verbosity::none);
  const auto &indices = info.block_indices;
  Block_Vector x(info.schur_block_sizes(), indices),
    d(info.schur_block_sizes(), indices);
  Paired_Block_Diagonal_Matrix X(info.psd_matrix_block_sizes(), indices);
  Paired_Block_Diagonal_Matrix Y(info.psd_matrix_block_sizes(), indices);
  std::vector<Matrix> bases;
  BigFloat t(1);
  t.gmp_float <<= 4096;
  x.set_zero();
  d.set_zero();
  X.set_zero();
  Y.set_zero();
  if(!indices.empty())
    {
      bases.emplace_back(2, 3);
      bases.emplace_back(1, 3);
      for(auto &basis : bases)
        Zero(basis);
      // q_0 = (1,0), q_1 = (1/t,1). In the upper triangle
      // the entire off-diagonal entry is the tiny 1/t times t.
      bases.at(0).Set(0, 0, 1);
      bases.at(0).Set(0, 1, BigFloat(1) / t);
      bases.at(0).Set(1, 1, 1);
      x.blocks.at(0).Set(0, 0, 1);
      x.blocks.at(0).Set(1, 0, t);
      X.blocks.at(0).Set(0, 0, 1);
      X.blocks.at(0).Set(1, 1, t);

      // For pair (0,1), q_1^T diag(t^2,1) q_1 = 2, not 1.
      // The other parity contributes another 3 to the same entry.
      bases.at(1).Set(0, 1, 1);
      X.blocks.at(1).Set(0, 0, t);
      Y.blocks.at(0).Set(0, 2, t * t);
      Y.blocks.at(0).Set(1, 3, 1);
      Y.blocks.at(1).Set(0, 1, 3);
      d.blocks.at(0).Set(3, 0, t * t);
      d.blocks.at(0).Set(4, 0, 4);
    }

  Paired_Block_Diagonal_Matrix P(info.psd_matrix_block_sizes(), indices);
  compute_primal_residues_by_terms(info, bases, x, X, P);
  subtract_traces_by_terms(info, bases, Y, d);
  const auto tolerance = 32 * limits::Epsilon<BigFloat>();
  REQUIRE(Abs(P.max_abs() - 1) < tolerance);
  REQUIRE(Abs(d.max_abs() - 1) < tolerance);
  if(!indices.empty())
    {
      P.blocks.at(0).Set(0, 1, P.blocks.at(0).Get(0, 1) - 1);
      P.blocks.at(0).Set(1, 0, P.blocks.at(0).Get(1, 0) - 1);
      d.blocks.at(0).Set(4, 0, d.blocks.at(0).Get(4, 0) + 1);
    }
  // 1/t left on the first diagonal is below working precision.
  REQUIRE(P.max_abs() < tolerance);
  REQUIRE(d.max_abs() < tolerance);
}
}

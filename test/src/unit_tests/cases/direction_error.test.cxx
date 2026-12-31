#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/compute_search_direction/compute_search_direction.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>

// compute_direction_error() for a direction with known errors.
//
// Two blocks of 3 constraints, and 2 free variables. L is diagonal, so that
// all results can be written down. A search direction doesn't have to come from
// a solve: for any dx, dy and dY, choose the right-hand sides p and d such that
// the direction leaves the residues r and w.
namespace Sdpb
{
namespace
{
constexpr int num_blocks = 2, height = 3, N = 2;

BigFloat B(const int block, const int k, const int n)
{
  return n == 0 ? 1 : k + 3 * block;
}
BigFloat L(const int block, const int k)
{
  return 1 << (block + k);
}
// Different numbers, for the errors and for dx
BigFloat w(const int block, const int k)
{
  return (block + 1) * (k - 1);
}
BigFloat dx(const int block, const int k)
{
  return 5 * block - k + 7;
}

class Two_Blocks final : public SDP_Source
{
public:
  [[nodiscard]] std::vector<SDP_Block_Size> block_sizes() const override
  {
    return std::vector<SDP_Block_Size>(num_blocks, {1, height});
  }
  [[nodiscard]] SDP_Objective objective() const override
  {
    return {0, {0, 0}, std::nullopt};
  }
  // Tr(A_k Y) = (1, k) Y_0 (1, k)^T + Y_1
  [[nodiscard]] SDP_Block read_block(const size_t index) const override
  {
    SDP_Block block{Matrix(height, N),
                    std::vector<BigFloat>(height, BigFloat(0)),
                    {Matrix(2, height), Matrix(1, height)}};
    for(int k = 0; k < height; ++k)
      {
        for(int n = 0; n < N; ++n)
          block.B.Set(k, n, B(index, k, n));
        block.bilinear_bases[0].Set(0, k, 1);
        block.bilinear_bases[0].Set(1, k, k);
        block.bilinear_bases[1].Set(0, k, 1);
      }
    return block;
  }
};
}

TEST_CASE("The error of a search direction from its residues",
          "[direction_error]")
{
  Test_Util::skip_without_two_processors_per_rank();
  const auto &env = Test_Util::environment();
  Timers timers(env, Verbosity::none);
  const auto block_info
    = Block_Info::create({1, 1}, {height, height}, 1, Verbosity::none);
  const auto &indices = block_info.block_indices;
  const Two_Blocks source;
  const SDP sdp(source, source.objective(), block_info, timers);

  const BigFloat dy[] = {3, -2}, v[] = {1, 2};
  // r = Q v, so r^T Q^{-1} r = v^T Q v = |L^{-1} B v|^2
  BigFloat p[N], r[N], v_Q_v(0), w_S_w(0);
  for(int n = 0; n < N; ++n)
    p[n] = r[n] = 0;
  for(int block = 0; block < num_blocks; ++block)
    for(int k = 0; k < height; ++k)
      {
        const BigFloat B_v = B(block, k, 0) * v[0] + B(block, k, 1) * v[1];
        const BigFloat S = L(block, k) * L(block, k);
        v_Q_v += B_v * B_v / S;
        w_S_w += w(block, k) * w(block, k) / S;
        for(int n = 0; n < N; ++n)
          {
            r[n] += B(block, k, n) * B_v / S;
            p[n] += B(block, k, n) * dx(block, k);
          }
      }

  // dY_0 = (1 0; 0 2), dY_1 = 3
  Paired_Block_Diagonal_Matrix dY(block_info.psd_matrix_block_sizes(),
                                  indices);
  dY.set_zero();
  Block_Vector dx_blocks(block_info.schur_block_sizes(), indices);
  SDP_Solver solver(Solver_Parameters(env), Verbosity::none, false, block_info,
                    sdp);
  solver.dual_residues = Block_Vector(block_info.schur_block_sizes(), indices);
  Schur_Complement_Cholesky schur_complement_cholesky;
  Matrix dy_matrix(N, 1), p_matrix(N, 1);
  for(int n = 0; n < N; ++n)
    {
      dy_matrix.Set(n, 0, dy[n]);
      // p is the sum over all processes
      p_matrix.Set(n, 0, mpi::Rank() == 0 ? p[n] + r[n] : BigFloat(0));
    }

  for(size_t index = 0; index < indices.size(); ++index)
    {
      const int block = indices[index];
      dY.get_block(index, 0).Set(0, 0, 1);
      dY.get_block(index, 0).Set(1, 1, 2);
      dY.get_block(index, 1).Set(0, 0, 3);
      Matrix S(height, height);
      Zero(S);
      for(int k = 0; k < height; ++k)
        {
          S.Set(k, k, L(block, k) * L(block, k));
          dx_blocks.blocks[index].Set(k, 0, dx(block, k));
          solver.dual_residues.blocks[index].Set(
            k, 0,
            (4 + 2 * k * k) + B(block, k, 0) * dy[0] + B(block, k, 1) * dy[1]
              + w(block, k));
        }
      schur_complement_cholesky.blocks.emplace_back(S);
    }

  const auto measure = [&](const BigFloat &scale_of_P) {
    std::vector<Staircase_Matrix> P;
    for(const size_t block : indices)
      {
        Matrix P_block(height, N);
        for(int k = 0; k < height; ++k)
          for(int n = 0; n < N; ++n)
            P_block.Set(k, n, scale_of_P * B(block, k, n) / L(block, k));
        P.emplace_back(P_block);
      }
    Q_Cholesky Q(N, mpi::COMM_WORLD);
    Q.syrk(P);
    Q.cholesky();
    return compute_direction_error(block_info, sdp, solver,
                                   schur_complement_cholesky, Q, p_matrix,
                                   dx_blocks, dy_matrix, dY, timers);
  };
  const BigFloat epsilon = 1000 * limits::Epsilon<BigFloat>();

  SECTION("known errors")
  {
    const auto error = measure(1);
    REQUIRE(Abs(error.primal_squared - v_Q_v) < epsilon * v_Q_v);
    REQUIRE(Abs(error.dual_squared - w_S_w) < epsilon * w_S_w);
    REQUIRE(Abs(error.max_primal_residue - std::max(Abs(r[0]), Abs(r[1])))
            < epsilon * v_Q_v);
    REQUIRE(Abs(error.max_dual_residue - 2) < epsilon);
    // An error of 2^-10 of the direction
    const BigFloat size_squared = (v_Q_v + w_S_w) * BigFloat(1 << 20);
    REQUIRE(std::abs(error.right_bits(size_squared) - 10) < 1e-6);
  }
  SECTION("A wrong factor of Q doesn't hide the error")
  {
    // With 2^40 Q in place of Q, delta_p^T Q^{-1} delta_p would be 2^40 times
    // too small, and the direction would have 20 more right bits
    const auto error = measure(1 << 20);
    REQUIRE(Abs(error.primal_squared - v_Q_v) < epsilon * v_Q_v);
  }
  SECTION("no error")
  {
    for(int n = 0; n < N; ++n)
      p_matrix.Set(n, 0, mpi::Rank() == 0 ? p[n] : BigFloat(0));
    for(size_t index = 0; index < indices.size(); ++index)
      for(int k = 0; k < height; ++k)
        solver.dual_residues.blocks[index].Set(
          k, 0,
          solver.dual_residues.blocks[index].Get(k, 0) - w(indices[index], k));
    const auto error = measure(1);
    REQUIRE(error.primal_squared == BigFloat(0));
    REQUIRE(error.max_primal_residue == BigFloat(0));
    REQUIRE(error.max_dual_residue == BigFloat(0));
    REQUIRE(error.right_bits(1) == double(gmp::Precision()));
  }
}
}

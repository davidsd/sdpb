#include "sdpb/sdpa_solve/SDP_Solver.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/run/find_jumps.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/run/step/compute_S.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/run/step/refine_point.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <unistd.h>

#include <array>
#include <filesystem>
#include <fstream>

// The end of a step in SDPA mode, for problems with one variable x and two
// blocks that are numbers:
//
//   primal: minimize c x with X_i = F_i x - F0_i >= 0
//   dual: maximize F0.Y with Y >= 0, F.Y = c
//
// The current point has X = Y = 1, so the Schur complement is F.F. x and Y
// don't have to solve the equations.
namespace Sdpb::Sdpa
{
namespace
{
constexpr auto reduced = Search_Direction_Precision::reduced;
constexpr auto full = Search_Direction_Precision::full;

using Pair = std::array<BigFloat, 2>;

struct Problem
{
  BigFloat c;
  Pair F, F_0;
};

// Is there an x with low <= x <= high? For c = 0 the problem has no primal
// objective. A dual point has Y_0 = Y_1 and the dual objective
// (low - high) Y_0. So it shows that there is no x if this is positive.
Problem interval(const BigFloat &low, const BigFloat &high)
{
  return {0, {1, -1}, {low, -high}};
}

// A file for all processes, removed at the end
class Problem_File
{
public:
  explicit Problem_File(const Problem &problem)
  {
    int pid = getpid();
    mpi::Broadcast(pid, 0, mpi::COMM_WORLD);
    path = std::filesystem::temp_directory_path()
           / ("sdpb_unit_tests_" + std::to_string(pid) + ".dat-s");
    if(mpi::Rank() == 0)
      {
        std::ofstream os(path);
        os.precision(300);
        os << "1\n2\n1 1\n" << problem.c << "\n";
        for(const int i : {0, 1})
          os << "0 " << i + 1 << " 1 1 " << problem.F_0.at(i) << "\n"
             << "1 " << i + 1 << " 1 1 " << problem.F.at(i) << "\n";
      }
    mpi::Barrier(mpi::COMM_WORLD);
  }
  Problem_File(const Problem_File &) = delete;
  Problem_File &operator=(const Problem_File &) = delete;
  ~Problem_File()
  {
    mpi::Barrier(mpi::COMM_WORLD);
    std::error_code ignored;
    if(mpi::Rank() == 0)
      std::filesystem::remove(path, ignored);
  }

  std::filesystem::path path;
};

struct Numbers
{
  BigFloat x;
  Pair X, Y;
};

struct Step
{
  // The point after the step, as the direction gives it
  Numbers new_point;
  BigFloat primal_length, dual_length;
  // --findDualFeasible
  bool find_dual_feasible = false;
  // What the steps should have left of the equations, this one included
  Residue_Errors expected_errors = {0, 0, 0};
};

struct End_Of_Step
{
  Numbers point;
  Jumps jumps;
};

// What step() makes of the new point if the direction has all bits or fewer.
// None if the step isn't good enough: with fewer bits it is computed again,
// with all bits the solve ends.
std::optional<End_Of_Step>
end_of_step(const Problem &problem, const Step &step,
            const Search_Direction_Precision precision)
{
  const auto &env = Test_Util::environment();
  Timers timers(env, Verbosity::none);
  const Problem_File file(problem);
  const auto block_info = Block_Info::create(env, file.path, Verbosity::none);
  const SDP sdp(file.path, block_info, timers);

  const auto &indices = block_info.block_indices;
  const auto matrix = [&](const Pair &entries) {
    Block_Diagonal_Matrix result({1, 1}, indices);
    for(size_t i = 0; i < indices.size(); ++i)
      result.blocks.at(i).Set(0, 0, entries.at(indices[i]));
    return result;
  };
  Matrix new_x(1, 1);
  new_x.Set(0, 0, step.new_point.x);

  Solver_Parameters parameters(env);
  parameters.detect_primal_feasible_jump = true;
  parameters.detect_dual_feasible_jump = true;
  parameters.find_dual_feasible = step.find_dual_feasible;
  const SDP_Solver solver(
    parameters, Verbosity::none, false, block_info,
    Solver_State{Matrix(1, 1), matrix({1, 1}), matrix({1, 1})});

  Block_Diagonal_Cholesky X_cholesky, Y_cholesky;
  cholesky_decomposition(
    solver.X, Cholesky_Factor::Prepare::solves_and_step_length, X_cholesky,
    indices, "X", Precision_Failure_Reason::cholesky_X);
  cholesky_decomposition(solver.Y, Cholesky_Factor::Prepare::step_length,
                         Y_cholesky, indices, "Y",
                         Precision_Failure_Reason::cholesky_Y);
  std::optional<Block_Sharers> sharers;
  if(block_info.shared_block)
    sharers.emplace(Block_Sharers{block_info.shared_block->processes->value,
                                  sdp.shared_block_F});
  Q_Cholesky S(1, mpi::COMM_WORLD);
  compute_S(sdp.sdp_blocks_F, sharers, solver.X, solver.Y, X_cholesky,
            Y_cholesky, From_Nonzeros_Of_F{1}, S, timers);
  S.cholesky();

  Primal_Point new_primal{new_x, matrix(step.new_point.X)};
  auto new_Y = matrix(step.new_point.Y);
  const Point_Refinement refinement{parameters, block_info, sdp, solver,
                                    X_cholesky, Y_cholesky, S,   timers};

  const auto jumps_or_failure = remove_errors_where_solve_ends(
    refinement, step.primal_length, step.dual_length, step.expected_errors,
    precision == full, new_primal, new_Y);
  if(std::holds_alternative<Precision_Failure>(jumps_or_failure))
    return std::nullopt;

  // On all processes
  const auto numbers = [&](const Block_Diagonal_Matrix &M) {
    Pair result{0, 0};
    for(size_t i = 0; i < indices.size(); ++i)
      result.at(indices[i]) = M.blocks.at(i).Get(0, 0);
    for(auto &number : result)
      number = mpi::AllReduce(number, mpi::SUM, mpi::COMM_WORLD);
    return result;
  };
  return End_Of_Step{
    {new_primal.x.Get(0, 0), numbers(new_primal.X), numbers(new_Y)},
    std::get<Jumps>(jumps_or_failure)};
}

BigFloat power_of_2(const unsigned exponent)
{
  BigFloat result(1);
  result.gmp_float <<= exponent;
  return result;
}
}

// Without a primal objective, a dual point ends the solve only if its objective
// is positive. The step leaves Y_0 != Y_1, and far from the origin this decides
// about the sign.
TEST_CASE("SDPA: without a primal objective the sign counts after refinement",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  const BigFloat far = power_of_2(80), error = 1 / power_of_2(40);
  // In a step of any length: the dual equations hold since an earlier one
  const auto step = [](const BigFloat &Y_1) {
    return Step{{0, {1, 1}, {1, Y_1}}, 0.5, 0.5};
  };

  // No x: the dual objective is Y_0, but the step leaves a negative number
  const auto empty = interval(far + 1, far);
  const auto found = end_of_step(empty, step(1 + error), reduced);
  REQUIRE(found);
  REQUIRE(found->jumps.dual);
  REQUIRE_FALSE(found->jumps.primal);
  REQUIRE(found->point.Y.at(0) == found->point.Y.at(1));
  // With all bits, the sign after the step decides if the point is refined
  const auto missed = end_of_step(empty, step(1 + error), full);
  REQUIRE(missed);
  REQUIRE_FALSE(missed->jumps.dual);
  REQUIRE(missed->point.Y.at(1) == 1 + error);

  // There is an x: the objective is -Y_0, but the step leaves a positive number
  const auto not_empty = interval(far, far + 1);
  for(const auto precision : {reduced, full})
    {
      const auto end = end_of_step(not_empty, step(1 - error), precision);
      REQUIRE(end);
      REQUIRE_FALSE(end->jumps.dual);
      REQUIRE_FALSE(end->jumps.primal);
      REQUIRE(end->point.Y.at(0) == end->point.Y.at(1));
    }
}

TEST_CASE("SDPA: without a primal objective Y must stay positive",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // The refined Y is (-1, -1)
  const Step step{{0, {1, 1}, {1, -3}}, 0.5, 0.5};
  // The step leaves the objective Y_0 low - Y_1 high = 3
  for(const auto precision : {reduced, full})
    REQUIRE_FALSE(end_of_step(interval(0, 1), step, precision));
  // It leaves -3. With fewer bits the sign isn't known before the refinement
  REQUIRE_FALSE(end_of_step(interval(0, -1), step, reduced));
  const auto end = end_of_step(interval(0, -1), step, full);
  REQUIRE(end);
  REQUIRE_FALSE(end->jumps.dual);
}

TEST_CASE("SDPA: without a primal objective a jump needs the dual equations",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  const auto empty = interval(1, 0);
  Step step{{0, {1, 1}, {1, 1}}, 0.5, 0.5};
  for(const auto precision : {reduced, full})
    {
      // No dual step was full yet
      step.expected_errors = {0, 0, 1};
      const auto end = end_of_step(empty, step, precision);
      REQUIRE(end);
      REQUIRE_FALSE(end->jumps.dual);
      // The primal equations aren't needed
      step.expected_errors = {1, 0, 0};
      const auto jump = end_of_step(empty, step, precision);
      REQUIRE(jump);
      REQUIRE(jump->jumps.dual);
    }
}

TEST_CASE("SDPA: without a dual objective a primal point needs c.x < 0",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // X = (x, x). The step left another X. There is a Y with Y_0 + Y_1 = c unless
  // c is negative.
  const Step step{{2, {1, 3}, {1, 1}}, 0.5, 0.5};
  for(const auto precision : {reduced, full})
    {
      const auto jump = end_of_step({-1, {1, 1}, {0, 0}}, step, precision);
      REQUIRE(jump);
      REQUIRE(jump->jumps.primal);
      REQUIRE(jump->point.X == Pair{2, 2});

      const auto end = end_of_step({1, {1, 1}, {0, 0}}, step, precision);
      REQUIRE(end);
      REQUIRE_FALSE(end->jumps.primal);
    }
  // x = 0 isn't positive
  const Step wrong{{0, {1, 1}, {1, 1}}, 0.5, 0.5};
  REQUIRE_FALSE(end_of_step({-1, {1, 1}, {0, 0}}, wrong, reduced));
  const auto end = end_of_step({-1, {1, 1}, {0, 0}}, wrong, full);
  REQUIRE(end);
  REQUIRE_FALSE(end->jumps.primal);
}

TEST_CASE("SDPA: check the primal jump when the refined dual loses its sign",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();
  const auto precision = GENERATE(reduced, full);
  // With x in [low, low+1], the dual objective changes from
  // (low+1) * error - 1 to -(1 - error/2) when the two entries agree.
  const auto low = power_of_2(80);
  const BigFloat error = 1 / power_of_2(40);
  const auto problem = interval(low, low + 1);
  const auto step = [&](const BigFloat &x) {
    return Step{{x, {1, 1}, {1, 1 - error}}, 1, 1};
  };
  const auto end = end_of_step(problem, step(low + BigFloat(0.5)), precision);
  REQUIRE(end);
  CHECK(end->jumps.primal);
  CHECK_FALSE(end->jumps.dual);
  CHECK(end->point.Y.at(0) == end->point.Y.at(1));
  CHECK(end->point.X == Pair{BigFloat(0.5), BigFloat(0.5)});
  // The second slack would be -1, even though the step supplied +1.
  CHECK_FALSE(end_of_step(problem, step(low + 2), precision));
}

TEST_CASE("SDPA: a possible dual jump doesn't hide a primal one",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // 0 <= x <= 4 and no primal objective. The primal step is full. A dual jump
  // is possible with fewer bits, but the objective is -4 Y_0.
  const auto problem = interval(0, 4);
  for(const auto precision : {reduced, full})
    {
      const auto end
        = end_of_step(problem, {{2, {1, 1}, {1, 1}}, 1, 0.5}, precision);
      REQUIRE(end);
      REQUIRE(end->jumps.primal);
      REQUIRE_FALSE(end->jumps.dual);
      REQUIRE(end->point.X == Pair{2, 2});
      // x = 5 isn't in the interval
      REQUIRE_FALSE(
        end_of_step(problem, {{5, {1, 1}, {1, 1}}, 1, 0.5}, precision));
    }
}

TEST_CASE("SDPA: after a primal jump the dual point can still be refined",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // minimize x with 0 <= x <= 4. The dual equation is Y_0 - Y_1 = 1.
  Problem problem = interval(0, 4);
  problem.c = 1;
  const BigFloat error = 1 / power_of_2(40);
  Step step{{2, {2, 2}, {2 + error, 1}}, 1, 0.5, true};
  for(const auto precision : {reduced, full})
    for(const int primal_length : {0, 1})
      {
        step.primal_length = primal_length;
        const auto end = end_of_step(problem, step, precision);
        REQUIRE(end);
        REQUIRE(end->jumps.primal == (primal_length == 1));
        REQUIRE(end->point.Y.at(0) - end->point.Y.at(1) == BigFloat(1));
      }
  // Without --findDualFeasible the solve doesn't end there
  step.find_dual_feasible = false;
  const auto end = end_of_step(problem, step, reduced);
  REQUIRE(end);
  REQUIRE(end->point.Y == step.new_point.Y);
}
}

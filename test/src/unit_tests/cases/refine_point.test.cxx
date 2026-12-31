#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/optimality.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/remove_errors_where_solve_ends.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/refine_point.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/initialize_schur_complement_solver.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>

// The end of a step, for problems in which each block is a number:
//
//   primal: minimize c.x with X_p = x_p >= 0, sum_p B_p x_p = b
//   dual: maximize b y with Y_p = c_p - B_p y >= 0
//
// The current point has X = Y = 1, so the Schur complement is 1 too. x and y
// don't have to solve the equations.
namespace Sdpb
{
namespace
{

class Scalar_Problem final : public SDP_Source
{
public:
  Scalar_Problem(std::vector<BigFloat> B, const BigFloat &b,
                 std::vector<BigFloat> c)
      : B(std::move(B)), b(b), c(std::move(c))
  {}
  [[nodiscard]] std::vector<SDP_Block_Size> block_sizes() const override
  {
    return std::vector<SDP_Block_Size>(c.size(), {1, 1});
  }
  [[nodiscard]] SDP_Objective objective() const override
  {
    return {0, {b}, std::nullopt};
  }
  [[nodiscard]] SDP_Block read_block(const size_t p) const override
  {
    SDP_Block block{Matrix(1, 1), {c.at(p)}, {Matrix(1, 1), Matrix(0, 1)}};
    block.B.Set(0, 0, B.at(p));
    block.bilinear_bases[0].Set(0, 0, 1);
    return block;
  }

private:
  std::vector<BigFloat> B;
  BigFloat b;
  std::vector<BigFloat> c;
};

Scalar_Problem one_number(const BigFloat &b, const BigFloat &c)
{
  return {{1}, b, {c}};
}

// Is there a y with low <= y <= high? The problem has no objective. A primal
// point has x_0 = x_1 and the primal objective (high - low) x_0. So it shows
// that there is no y if this is negative.
Scalar_Problem interval(const BigFloat &low, const BigFloat &high)
{
  return {{-1, 1}, 0, {-low, high}};
}

struct Numbers
{
  std::vector<BigFloat> x, X;
  BigFloat y;
  std::vector<BigFloat> Y;
};

Matrix number_as_matrix(const BigFloat &number)
{
  Matrix result(1, 1);
  result.Set(0, 0, number);
  return result;
}

struct Step
{
  // The point before the step
  std::vector<BigFloat> x;
  BigFloat y;
  // The point after it, as the direction gives it
  Numbers new_point;
  BigFloat primal_length, dual_length;
  // --findPrimalFeasible, --findDualFeasible
  Feasibility find = {false, false};
  // What the steps should have left of the equations, this one included
  Residue_Errors expected_errors = {0, 0, 0};
};

struct End_Of_Step
{
  Numbers point;
  Jumps jumps;
};

std::optional<End_Of_Step>
end_of_step(const Scalar_Problem &source, const Step &step)
{
  const auto &env = Test_Util::environment();
  Timers timers(env, Verbosity::none);
  const std::vector<size_t> ones(source.block_sizes().size(), 1);
  const auto block_info = Block_Info::create(ones, ones, 1, Verbosity::none);
  const SDP sdp(source, source.objective(), block_info, timers);

  const auto &indices = block_info.block_indices;
  const auto vector = [&](const std::vector<BigFloat> &entries) {
    Block_Vector result(block_info.schur_block_sizes(), indices);
    for(size_t i = 0; i < indices.size(); ++i)
      result.blocks.at(i).Set(0, 0, entries.at(indices[i]));
    return result;
  };
  const auto matrix = [&](const std::vector<size_t> &sizes,
                          const std::vector<BigFloat> &entries) {
    Paired_Block_Diagonal_Matrix result(sizes, indices);
    result.set_zero();
    for(size_t i = 0; i < indices.size(); ++i)
      result.get_block(i, 0).Set(0, 0, entries.at(indices[i]));
    return result;
  };
  const std::vector<BigFloat> unit(ones.size(), BigFloat(1));
  const auto psd_sizes = block_info.psd_matrix_block_sizes();
  const auto pairings
    = matrix(block_info.bilinear_pairing_block_sizes(), unit);

  Solver_Parameters parameters(env);
  parameters.detect_primal_feasible_jump = true;
  parameters.detect_dual_feasible_jump = true;
  parameters.find_primal_feasible = step.find.primal;
  parameters.find_dual_feasible = step.find.dual;
  SDP_Solver solver(parameters, Verbosity::none, false, block_info, sdp,
                    Solver_State{vector(step.x), matrix(psd_sizes, unit),
                                 number_as_matrix(step.y),
                                 matrix(psd_sizes, unit), std::nullopt});

  Block_Diagonal_Cholesky X_cholesky, Y_cholesky;
  cholesky_decomposition(
    solver.X, Cholesky_Factor::Prepare::solves_and_step_length, X_cholesky,
    indices, "X", Precision_Failure_Reason::cholesky_X);
  cholesky_decomposition(solver.Y, Cholesky_Factor::Prepare::step_length,
                         Y_cholesky, indices, "Y",
                         Precision_Failure_Reason::cholesky_Y);
  Schur_Complement_Cholesky schur_complement_cholesky;
  Block_Matrix schur_off_diagonal;
  std::vector<std::optional<int>> inverse_precision;
  Q_Cholesky Q(1, mpi::COMM_WORLD);
  REQUIRE_FALSE(initialize_schur_complement_solver(
    env, block_info, sdp, pairings, pairings, schur_complement_cholesky,
    inverse_precision, schur_off_diagonal, Q, timers, Verbosity::none));

  Primal_Point new_primal{vector(step.new_point.x),
                          matrix(psd_sizes, step.new_point.X)};
  Dual_Point new_dual{number_as_matrix(step.new_point.y),
                      matrix(psd_sizes, step.new_point.Y)};
  const Point_Refinement refinement{parameters,
                                    block_info,
                                    sdp,
                                    solver,
                                    X_cholesky,
                                    Y_cholesky,
                                    schur_complement_cholesky,
                                    schur_off_diagonal,
                                    Q,
                                    timers};

  const auto jumps_or_failure = remove_errors_where_solve_ends(
    refinement, step.primal_length, step.dual_length, step.expected_errors,
    new_primal, new_dual);
  if(std::holds_alternative<Precision_Failure>(jumps_or_failure))
    return std::nullopt;

  // On all processes
  const auto numbers = [&](const auto &get_number) {
    std::vector<BigFloat> result(ones.size(), BigFloat(0));
    for(size_t i = 0; i < indices.size(); ++i)
      result.at(indices[i]) = get_number(i);
    for(auto &number : result)
      number = mpi::AllReduce(number, mpi::SUM, mpi::COMM_WORLD);
    return result;
  };
  return End_Of_Step{
    {numbers([&](size_t i) { return new_primal.x.blocks.at(i).Get(0, 0); }),
     numbers([&](size_t i) { return new_primal.X.get_block(i, 0).Get(0, 0); }),
     new_dual.y.Get(0, 0),
     numbers([&](size_t i) { return new_dual.Y.get_block(i, 0).Get(0, 0); })},
    std::get<Jumps>(jumps_or_failure)};
}

BigFloat power_of_2(const unsigned exponent)
{
  BigFloat result(1);
  result.gmp_float <<= exponent;
  return result;
}
}

TEST_CASE("A primal jump counts only with X computed from x", "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // The step from x = 2^400 leaves x = -1, which solves x = b. But X = x isn't
  // positive. The step left X = 1: next to 2^400, its error is below the
  // rounding errors.
  const BigFloat large = power_of_2(400);
  const auto infeasible = one_number(-1, 0);
  REQUIRE_FALSE(
    end_of_step(infeasible, {{large}, 0, {{-1}, {1}, 0, {1}}, 1, 0}));

  // The same for x = b = 2, where X = 2 is feasible
  const auto feasible = one_number(2, 0);
  {
    const auto end
      = end_of_step(feasible, {{large}, 0, {{2}, {1}, 0, {1}}, 1, 0});
    REQUIRE(end);
    REQUIRE(end->jumps.primal);
    REQUIRE(end->point.x.at(0) == BigFloat(2));
    REQUIRE(end->point.X.at(0) == BigFloat(2));
  }
}

TEST_CASE("The solver goes on with the point that was checked",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // y = 2^768 and dy = -2^768 leave y = 0, and Y = 1. The dual equation
  // -1 = y + Y needs y = -2. If the change were added to dy, it would be
  // lost.
  const BigFloat large = power_of_2(768);
  const auto problem = one_number(0, -1);
  {
    const auto end
      = end_of_step(problem, {{0}, large, {{0}, {1}, 0, {1}}, 0, 1});
    REQUIRE(end);
    REQUIRE(end->jumps.dual);
    REQUIRE(end->point.y == BigFloat(-2));
    REQUIRE(end->point.Y.at(0) == BigFloat(1));
  }
}

TEST_CASE("A primal jump doesn't ask for the dual equations", "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // b = 1 and c = 0: x = X = 1, but y = 0, Y = 1 don't solve 0 = y + Y
  const auto problem = one_number(1, 0);
  {
    const auto end
      = end_of_step(problem, {{0}, 0, {{1}, {1}, 0, {1}}, 1, 0, {true, true}});
    REQUIRE(end);
    REQUIRE(end->jumps.primal);
    REQUIRE(end->point.X.at(0) == BigFloat(1));
    REQUIRE(end->point.y == BigFloat(0));
  }
}

TEST_CASE("A refinement must leave X positive", "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // X = x = b is negative
  const auto infeasible = one_number(-1, 0);
  {
    const auto end = end_of_step(
      infeasible, {{0}, 0, {{0}, {1}, 0, {1}}, 0, 0, {true, false}});
    REQUIRE(end);
    REQUIRE(end->point.x.at(0) == BigFloat(0));
    REQUIRE(end->point.X.at(0) == BigFloat(1));
  }
}

TEST_CASE("The end of a solve is refined as far as possible", "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // The errors of x = b and of 0 = y + Y are far below the thresholds, but they
  // aren't rounding errors
  const BigFloat error = 1 / power_of_2(200);
  const auto problem = one_number(2, 0);
  const Numbers inexact{{2 + error}, {2 + error}, -1 + error, {1}};
  {
    const auto primal = end_of_step(problem, {{0}, 0, inexact, 1, 0});
    REQUIRE(primal);
    REQUIRE(primal->jumps.primal);
    REQUIRE(primal->point.x.at(0) == BigFloat(2));
    REQUIRE(primal->point.X.at(0) == BigFloat(2));

    // With c = 0 and y negative, only b < 0 certifies a dual jump.
    const auto dual = end_of_step(one_number(-2, 0), {{0}, 0, inexact, 0, 1});
    REQUIRE(dual);
    REQUIRE(dual->jumps.dual);
    REQUIRE(dual->point.y + dual->point.Y.at(0) == BigFloat(0));

    // Another step goes on with its errors
    const auto other = end_of_step(problem, {{0}, 0, inexact, 0, 0});
    REQUIRE(other);
    REQUIRE(other->point.x == inexact.x);
    REQUIRE(other->point.y == inexact.y);
  }
}

// Without an objective, a primal point ends the solve only if its objective is
// negative. The step leaves x_0 != x_1, and far from the origin this decides
// about the sign.
TEST_CASE("Without an objective the sign counts after the refinement",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  const BigFloat far = power_of_2(80), error = 1 / power_of_2(40);
  // In a step of any length: the primal equations hold since an earlier one
  const auto step = [](const BigFloat &x_1) {
    return Step{{1, 1}, 0, {{1, x_1}, {1, 1}, 0, {1, 1}}, 0.5, 0.5};
  };
  const auto check_primal_equations = [](const End_Of_Step &end) {
    REQUIRE(end.point.x.at(0) == end.point.x.at(1));
    REQUIRE(end.point.X == end.point.x);
  };

  // No y: the objective is -x_0, but the step leaves a positive number
  const auto empty = interval(far + 1, far);
  const auto missed = end_of_step(empty, step(1 + error));
  REQUIRE(missed);
  REQUIRE_FALSE(missed->jumps.primal);
  REQUIRE(missed->point.x.at(1) == 1 + error);

  // There is a y: the objective is x_0, but the step leaves a negative number
  const auto not_empty = interval(far, far + 1);
  {
    const auto end = end_of_step(not_empty, step(1 - error));
    REQUIRE(end);
    REQUIRE_FALSE(end->jumps.primal);
    REQUIRE_FALSE(end->jumps.dual);
    check_primal_equations(*end);
  }
}

TEST_CASE("Without an objective a primal point counts only if it is positive",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // The refined x is -1
  const Step step{{0, 0}, 0, {{-1, -1}, {1, 1}, 0, {1, 1}}, 0.5, 0.5};
  // The objective x_0 is negative
  REQUIRE_FALSE(end_of_step(interval(0, 1), step));
  const auto end = end_of_step(interval(1, 0), step);
  REQUIRE(end);
  REQUIRE_FALSE(end->jumps.primal);
}

TEST_CASE("Without an objective a primal jump needs the primal equations",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // No step was full yet
  Step step{{1, 1}, 0, {{1, 1}, {1, 1}, 0, {1, 1}}, 0.5, 0.5};
  const auto check = [&] {
    {
      const auto end = end_of_step(interval(1, 0), step);
      REQUIRE(end);
      REQUIRE_FALSE(end->jumps.primal);
    }
  };
  step.expected_errors = {1, 0, 0};
  check();
  step.expected_errors = {0, 1, 0};
  check();
  // The dual equations aren't needed
  step.expected_errors = {0, 0, 1};
  {
    const auto end = end_of_step(interval(1, 0), step);
    REQUIRE(end);
    REQUIRE(end->jumps.primal);
  }
}

TEST_CASE("With both jumps, the solve ends with the dual one",
          "[refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();

  // The step is full on both sides. x isn't refined: a point with -1 = x < 0
  // would be refused.
  const auto problem = interval(0, 4);
  const Step step{{1, 1}, 0, {{-1, -1}, {1, 1}, 2, {2, 2}}, 1, 1};
  {
    const auto end = end_of_step(problem, step);
    REQUIRE(end);
    REQUIRE(end->jumps.dual);
    REQUIRE(end->point.x == step.new_point.x);
    REQUIRE(end->point.Y == step.new_point.Y);
  }
}
}

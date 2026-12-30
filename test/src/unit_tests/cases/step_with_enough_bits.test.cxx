#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdpa_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/Direction_Accuracy.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/step_with_enough_bits.hxx"
#include "unit_tests/util/environment.hxx"

#include <boost/io/ios_state.hpp>
#include <catch2/catch_amalgamated.hpp>

#include <sstream>
#include <type_traits>
#include <vector>

// Which steps are computed, and what happens if they fail
namespace Sdpb
{
namespace
{
// What step_with_enough_bits() uses of an SDP_Solver, for X = Y = 1
struct Solver
{
  Block_Diagonal_Matrix X{{1}, {0}}, Y{{1}, {0}};
  BigFloat primal_objective = 0, dual_objective = 0;
  Direction_Accuracy direction_accuracy;
  Repeated_Steps repeated_steps;
  std::optional<double> direction_bits;

  // After the first step, direction_accuracy knows what it lost
  explicit Solver(const bool had_a_step)
  {
    for(auto *matrix : {&X, &Y})
      matrix->blocks.at(0).Set(0, 0, 1);
    if(!had_a_step)
      return;
    Q_Cholesky Q(1, mpi::COMM_SELF);
    Matrix one(1, 1);
    one.Set(0, 0, 1);
    Q.set_upper(one);
    Q.cholesky();
    direction_accuracy.record_lost_bits(Q);
  }
};

// Each entry is a step: with fewer bits, or with all
enum class Bits
{
  fewer,
  all
};

struct Attempts
{
  std::vector<Bits> steps;
  Repeated_Steps repeated_steps;
  std::optional<Precision_Failure> thrown;
};

Attempts try_steps(const Solver_Parameters &parameters, const bool had_a_step,
                   const bool step_as_feasible, const bool fewer_are_enough,
                   const bool all_are_enough,
                   const std::optional<double> full_bits = 24)
{
  Solver solver(had_a_step);
  Attempts result;
  const auto step = [&](const std::optional<Factor_Accuracy> &accuracy)
    -> std::optional<Precision_Failure> {
    result.steps.push_back(accuracy ? Bits::fewer : Bits::all);
    if(accuracy)
      solver.direction_bits = 12;
    else if(full_bits)
      solver.direction_bits = *full_bits;
    if(accuracy ? fewer_are_enough : all_are_enough)
      return std::nullopt;
    return Precision_Failure(Precision_Failure_Reason::dual_jump);
  };
  try
    {
      step_with_enough_bits(parameters, Verbosity::none, step_as_feasible,
                            solver, step);
    }
  catch(const Higher_Precision_Needed &e)
    {
      result.thrown = e.failure;
    }
  result.repeated_steps = solver.repeated_steps;
  return result;
}
}

TEST_CASE("A step is computed again only if all bits can help",
          "[step_with_enough_bits]")
{
  using Steps = std::vector<Bits>;
  Solver_Parameters parameters(Test_Util::environment());
  REQUIRE(parameters.search_direction_precision
          == Search_Direction_Precision::reduced);

  // had_a_step, step_as_feasible, fewer_are_enough, all_are_enough
  const auto good = try_steps(parameters, true, false, true, true);
  REQUIRE(good.steps == Steps{Bits::fewer});
  REQUIRE(good.repeated_steps.total == 0);
  REQUIRE_FALSE(good.thrown);

  const auto repeated = try_steps(parameters, true, false, false, true);
  REQUIRE(repeated.steps == Steps{Bits::fewer, Bits::all});
  REQUIRE(repeated.repeated_steps.total == 1);
  REQUIRE_FALSE(repeated.thrown);
  REQUIRE(repeated.repeated_steps.below_minimum == 0);

  const auto low = try_steps(parameters, true, false, false, true, 23.99);
  REQUIRE(low.repeated_steps.below_minimum == 1);
  REQUIRE_FALSE(low.thrown);

  const auto failed
    = try_steps(parameters, true, false, false, false, std::nullopt);
  REQUIRE(failed.thrown);
  REQUIRE(failed.repeated_steps.below_minimum == 0);

  const auto first_low = try_steps(parameters, false, false, true, true, 12);
  REQUIRE(first_low.repeated_steps.below_minimum == 0);

  const auto hopeless = try_steps(parameters, true, false, false, false);
  REQUIRE(hopeless.steps == Steps{Bits::fewer, Bits::all});
  REQUIRE(hopeless.thrown);
  REQUIRE(hopeless.thrown->reason == Precision_Failure_Reason::dual_jump);
  REQUIRE(hopeless.thrown->detail == "dual_jump");

  // Without an estimate the first step has all bits, so it isn't computed again
  const auto first = try_steps(parameters, false, false, true, false);
  REQUIRE(first.steps == Steps{Bits::all});
  REQUIRE(first.repeated_steps.total == 0);
  REQUIRE(first.thrown);

  // The gap Tr(X Y), 1 for each process, is closed with the larger threshold.
  // Then only the errors of the last direction can be in the way of an answer.
  parameters.duality_gap_threshold = mpi::Size();
  const auto open = try_steps(parameters, true, true, true, true);
  REQUIRE(open.steps == Steps{Bits::fewer});
  parameters.duality_gap_threshold = mpi::Size() + 1;
  const auto closed = try_steps(parameters, true, true, true, true);
  REQUIRE(closed.steps == Steps{Bits::all});
  REQUIRE(closed.repeated_steps.total == 0);
  // At a point that isn't feasible the gap means nothing
  const auto infeasible = try_steps(parameters, true, false, true, true);
  REQUIRE(infeasible.steps == Steps{Bits::fewer});

  parameters.search_direction_precision = Search_Direction_Precision::full;
  const auto full = try_steps(parameters, true, false, true, false);
  REQUIRE(full.steps == Steps{Bits::all});
  REQUIRE(full.repeated_steps.total == 0);
  REQUIRE(full.thrown);
}

// Seed only the loss estimate with an identity factor. The small initial
// matrices make the resulting precision inadequate for the actual step.
// Compare the retry to a single full step from the same point.
TEST_CASE("Both drivers discard a direction with fewer than 24 right bits",
          "[step_with_enough_bits][refine_point]")
{
  Test_Util::skip_without_two_processors_per_rank();
  const auto &env = Test_Util::environment();
  Solver_Parameters parameters(env);
  parameters.initial_matrix_scale_primal = BigFloat("1e-14");
  parameters.initial_matrix_scale_dual = BigFloat("1e-14");
  parameters.max_iterations = 1;
  Timers timers(env, Verbosity::none);
  const auto check = [&](const auto &info, const auto &sdp, auto make_solver) {
    auto retry = make_solver();
    auto reference = make_solver();
    Q_Cholesky identity(1, mpi::COMM_SELF);
    Matrix one(1, 1);
    one.Set(0, 0, 1);
    identity.set_upper(one);
    identity.cholesky();
    retry.direction_accuracy.record_lost_bits(identity);
    const auto run = [&](auto &solver, Verbosity verbosity) {
      return solver.run(env, parameters, verbosity, {}, info, sdp,
                        std::chrono::high_resolution_clock::now(), {}, timers);
    };
    std::ostringstream log;
    {
      boost::io::ios_all_saver restore(std::cout);
      std::cout.rdbuf(log.rdbuf());
      run(retry, Verbosity::debug);
    }
    run(reference, Verbosity::none);
    INFO(log.str());
    CHECK(retry.repeated_steps.total == 1);
    CHECK(reference.repeated_steps.total == 0);
    CHECK(retry.num_iterations == 1);
    CHECK(reference.num_iterations == 1);
    if(mpi::Rank() == 0)
      {
        const std::string prefix
          = "Right bits of the search direction: at most ";
        const auto text = log.str();
        const auto first = text.find(prefix);
        const auto repeat
          = text.find("Compute the step again with full precision: The search "
                      "direction has too few right bits.");
        const auto second = text.find(prefix, first + 1);
        CHECK(first < repeat);
        CHECK(repeat < second);
        CHECK(text.find(" (full precision)", second) != std::string::npos);
        CHECK(text.find(prefix, second + 1) == std::string::npos);
        if(first != std::string::npos)
          CHECK(std::stod(text.substr(first + prefix.size())) < 24);
      }
    const auto equal = [](const Matrix &a, const Matrix &b) {
      for(int64_t i = 0; i < a.Height(); ++i)
        for(int64_t j = 0; j < a.Width(); ++j)
          CHECK(a.Get(i, j) == b.Get(i, j));
    };
    const auto compare_blocks = [&](const auto &a, const auto &b) {
      for(size_t i = 0; i < a.blocks.size(); ++i)
        equal(a.blocks.at(i), b.blocks.at(i));
    };
    compare_blocks(retry.X, reference.X);
    compare_blocks(retry.Y, reference.Y);
    if constexpr(std::is_same_v<decltype(retry), SDP_Solver>)
      {
        compare_blocks(retry.x, reference.x);
        equal(retry.y, reference.y);
      }
    else
      equal(retry.x, reference.x);
  };
  const std::filesystem::path root = "test/data/end-to-end_tests";
  SECTION("polynomial")
  {
    const auto path = root / "1d/output/sdp";
    const auto info = Block_Info::create(env, path, Verbosity::none);
    const SDP sdp(path, info, timers);
    check(info, sdp, [&] {
      return SDP_Solver(parameters, Verbosity::none, false, info, sdp);
    });
  }
  SECTION("SDPA")
  {
    const auto path = root / "sdpa/example1/input/example1.dat-s";
    const auto info = Sdpa::Block_Info::create(env, path, Verbosity::none);
    const Sdpa::SDP sdp(path, info, timers);
    check(info, sdp, [&] {
      return Sdpa::SDP_Solver(parameters, Verbosity::none, false, info);
    });
  }
}
}

#include "sdpb/sdp_solve/SDP_Solver/initial_point.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/optimality.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/refine_point.hxx"
#include <catch2/catch_amalgamated.hpp>

namespace Sdpb
{
TEST_CASE("Equal objectives can be wrong on small data", "[optimality]")
{
  const BigFloat threshold("1e-30");
  const BigFloat tiny("1e-32");
  REQUIRE(tiny < threshold);
  REQUIRE_FALSE(is_small_relative_to(tiny, threshold, tiny));
  REQUIRE(is_small_relative_to(tiny, threshold, 0));
  REQUIRE_FALSE(is_small_relative_to(threshold, threshold, 100));
  // A large multiplier turns one small residual into an order-one
  // change of the objective. Its sign must not matter.
  REQUIRE_FALSE(are_objective_changes_small(threshold, -1, 0, 0));
  REQUIRE_FALSE(are_objective_changes_small(threshold, 0, 1, 0));
  REQUIRE_FALSE(are_objective_changes_small(threshold, 0, 0, -1));
  REQUIRE(are_objective_changes_small(threshold, tiny, tiny, tiny));
}

TEST_CASE("When rounding errors count as zero", "[optimality]")
{
  REQUIRE_FALSE(rounding_errors_count_as_zero(256, false));
  REQUIRE_FALSE(rounding_errors_count_as_zero(1024, true));
  REQUIRE(rounding_errors_count_as_zero(160, true));
  BigFloat power(1);
  power.gmp_float <<= 192;
  REQUIRE(relative_rounding_error(160) * power == BigFloat(1000));
}
TEST_CASE("A well scaled equation cannot hide another jump residual",
          "[optimality]")
{
  Block_Vector r({2}, {0}), bounds({2}, {0});
  r.blocks.front().Set(0, 0, 100);
  r.blocks.front().Set(1, 0, -3);
  bounds.blocks.front().Set(0, 0, 100);
  bounds.blocks.front().Set(1, 0, 1);
  REQUIRE(max_excess_over_rounding_bounds(r, bounds, 3) == BigFloat(2));
  REQUIRE(max_excess_over_rounding_bounds(r, bounds, 4) == BigFloat(0));
}

TEST_CASE("A cold start can be off scale", "[optimality]")
{
  const BigFloat small("1e-60");
  REQUIRE(is_initial_point_off_scale(true, 1, small, 1));
  REQUIRE(is_initial_point_off_scale(true, 1, 1, small));
  REQUIRE_FALSE(is_initial_point_off_scale(false, 1, small, small));
  REQUIRE_FALSE(is_initial_point_off_scale(true, 2, small, small));
}
}

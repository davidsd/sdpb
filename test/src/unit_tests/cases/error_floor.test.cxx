#include "catch2/catch_amalgamated.hpp"

#include "sdp_solve/SDP_Solver/run/error_floor.hxx"

#include <El.hpp>

// --errorFloorFactor's thresholds,
// max(threshold, K * 2^-prec * |scale|), against values formed independently
// (El::BigFloat powers of 2, and exact cases).

TEST_CASE("error_floor_threshold")
{
  const El::BigFloat thr("1e-30", 10);
  const mp_bitcnt_t prec = 256;
  // 2^-256 formed by repeated halving, independently of mpf_div_2exp
  El::BigFloat u(1);
  for(mp_bitcnt_t i = 0; i < prec; ++i)
    u /= El::BigFloat(2);

  SECTION("off: K = 0 returns the threshold, whatever the scale")
  {
    REQUIRE(error_floor_threshold(thr, El::BigFloat(0), El::BigFloat("1e300", 10),
                                  prec)
            == thr);
    REQUIRE(error_floor_threshold(thr, El::BigFloat(-5), El::BigFloat("1e300", 10),
                                  prec)
            == thr);
  }
  SECTION("floor above the threshold: K u S")
  {
    const El::BigFloat K(100), S("1e50", 10);
    const auto t = error_floor_threshold(thr, K, S, prec);
    const El::BigFloat expected = K * S * u; // 8.636e-26
    REQUIRE(El::Abs(t - expected) <= El::BigFloat("1e-70", 10) * expected);
    REQUIRE(t > El::BigFloat("8.63e-26", 10));
    REQUIRE(t < El::BigFloat("8.64e-26", 10));
    // the sign of the scale doesn't matter
    REQUIRE(error_floor_threshold(thr, K, -S, prec) == t);
  }
  SECTION("floor below the threshold: the threshold")
  {
    REQUIRE(error_floor_threshold(thr, El::BigFloat(100), El::BigFloat("1e10", 10),
                                  prec)
            == thr);
    REQUIRE(error_floor_threshold(thr, El::BigFloat(100), El::BigFloat(0), prec)
            == thr);
  }
  SECTION("exact powers of 2")
  {
    // K = 2^3, S = 2^300, prec 256: 2^47 exactly
    El::BigFloat S(1), expected(1);
    for(int i = 0; i < 300; ++i)
      S *= El::BigFloat(2);
    for(int i = 0; i < 47; ++i)
      expected *= El::BigFloat(2);
    REQUIRE(error_floor_threshold(thr, El::BigFloat(8), S, prec) == expected);
  }
  SECTION("per residue: P, p and D each get their own scale")
  {
    const El::BigFloat dthr("1e-40", 10);
    const auto t = error_floor_thresholds(thr, dthr, El::BigFloat(1000),
                                          El::BigFloat("1e20", 10),
                                          El::BigFloat("1e60", 10),
                                          El::BigFloat("1e45", 10), prec);
    REQUIRE(t.P == thr); // 1e3 * 1e20 * 8.6e-78 < 1e-30
    REQUIRE(El::Abs(t.p - El::BigFloat("1e63", 10) * u)
            <= El::BigFloat("1e-70", 10) * t.p);
    REQUIRE(El::Abs(t.D - El::BigFloat("1e48", 10) * u)
            <= El::BigFloat("1e-70", 10) * t.D);
  }
}

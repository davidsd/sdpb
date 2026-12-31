#include <catch2/catch_amalgamated.hpp>
#include "sdpb/sdp_solve/to_original_basis.hxx"
#include "sdpb/sdp_solve/z_normalization.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "test_util/diff.hxx"

#include <cmath>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace Sdpb
{
// z.txt's eliminated component z_k is formed so that the written decimals
// satisfy n.z == 1 (sdpb/sdp_solve/z_normalization.hxx).

using Test_Util::REQUIRE_Equal::diff;

namespace
{
// log2|n.z - 1| for the values of n (as SDPB holds them) and the decimals
// of z, at 5000 bits (exact enough here)
int log2_error(const std::vector<std::string> &n,
               const std::vector<std::string> &z)
{
  REQUIRE(n.size() == z.size());
  Scoped_Boost_Float_Precision precision(5000);
  Boost_Float nz = -1;
  for(size_t i = 0; i < n.size(); ++i)
    nz += Boost_Float(n[i]) * Boost_Float(z[i]);
  if(nz == 0)
    return std::numeric_limits<int>::min();
  int exponent;
  frexp(nz, &exponent);
  return exponent;
}

const std::string sqrt_half
  = "0.7071067811865475244008443621048490392848359376884740365883398689953"
    "6623923105351942519376716382078636750692311545614851246241802792536860"
    "632206074854996791570661133296375279637789997525057639103028574";
const std::string inv_pi
  = "0.3183098861837906715377675267450287240689192914809128974953346881177"
    "9359526845307018022760553250617191214568545351591607378582369222915730"
    "575593482146339967845847993387481815514615549279385061537743478";
const std::string third = "-0.333333333333333333333333333333333333333333333"
                          "33333333333333333333333333333333333333333";
}

TEST_CASE("z_normalization")
{
  SECTION("huge y at low precision: written z has n.z == 1")
  {
    // y as SDPB at 64 bits would print it (~20 digits); |n_i y_i| ~ 1e84
    const std::vector<std::string> y{"-9.5179409895920326840e+83",
                                     "4.4741791903159498881e+84"};
    const std::vector<std::string> n{third, sqrt_half, inv_pi};
    for(const mp_bitcnt_t precision : {64, 128, 832})
      for(const size_t k : {0, 1, 2})
        {
          DYNAMIC_SECTION("precision=" << precision << " k=" << k)
          {
            const auto z = z_normalization::z_entries(y, n, k, precision);
            REQUIRE(z.size() == 3);
            // the other components are y's strings
            auto z_without_k = z;
            z_without_k.erase(z_without_k.begin() + k);
            DIFF(z_without_k, y);
            const int error = log2_error(n, z);
            CAPTURE(z[k], error);
            REQUIRE(error <= -static_cast<int>(precision) - 32);
            // the self-check agrees
            REQUIRE(z_normalization::normalization_error(z, n, k, precision)
                    <= ldexp(Boost_Float(1), -static_cast<int>(precision)));
          }
        }
  }

  SECTION("z_k formed at the solver's precision fails the same check")
  {
    // The old way: z_0 = (1 - n_1 y_1 - n_2 y_2) / n_0 at 64 bits,
    // printed with 20 digits. Shows that the check above can fail.
    const std::vector<std::string> y{"-9.5179409895920326840e+83",
                                     "4.4741791903159498881e+84"};
    const std::vector<std::string> n{sqrt_half, third, inv_pi};
    Boost_Float z0;
    {
      Scoped_Boost_Float_Precision precision(64);
      z0 = (1 - Boost_Float(n[1]) * Boost_Float(y[0])
            - Boost_Float(n[2]) * Boost_Float(y[1]))
           / Boost_Float(n[0]);
    }
    std::ostringstream os;
    os.precision(20);
    os << z0;
    const std::vector<std::string> z{os.str(), y[0], y[1]};
    REQUIRE(log2_error(n, z) > 100);
    // and the self-check flags it
    REQUIRE(z_normalization::normalization_error(z, n, 0, 64)
            > ldexp(Boost_Float(1), -64));
  }

  SECTION("one component (N = 1)")
  {
    const std::vector<std::string> n{inv_pi};
    const auto z = z_normalization::z_entries({}, n, 0, 64);
    REQUIRE(z.size() == 1);
    REQUIRE(log2_error(n, z) <= -64 - 32);
  }
}
}

TEST_CASE("z_normalization uses the writer's index")
{
  using namespace Sdpb;
  std::istringstream input(R"({"normalization":["1","1"],"eliminated":1})");
  const auto n = read_normalization_stream(input);
  const auto z
    = z_normalization::z_entries({"3"}, n.values, n.eliminated, 128);
  REQUIRE(Boost_Float(z.at(0)) == 3);
  REQUIRE(Boost_Float(z.at(1)) == -2);

  std::istringstream legacy(
    R"({"normalization":["1","1.000000000000000000000000000001"]})");
  REQUIRE(read_normalization_stream(legacy).eliminated == 1);
  for(const auto &index : {"-1", "0", "2", "null"})
    {
      std::istringstream bad(
        std::string(R"({"normalization":["0","1"],"eliminated":)") + index
        + "}");
      REQUIRE_THROWS(read_normalization_stream(bad));
    }
}

TEST_CASE("Sparse functional basis")
{
  using namespace Sdpb;
  // The columns are (2,-1) and (0,3/2).
  std::istringstream input(
    "functional_basis 2\n2 0.1\n0 2 0 1p1 1 -1p0\n1 1 1 3p-1\n");
  const SDP_Normalization working{{"-1", "1"}, 1};
  const auto result = apply_working_basis(input, {"3"}, working, 256);
  REQUIRE(result.at(0) == 6);
  REQUIRE(result.at(1) == 3);
  // T is upper triangular with ones on and above its diagonal.
  // Both of the first two rows contain (1 - 10^200) + 10^200.
  for(const auto bits : {320, 512})
    {
      std::istringstream triangular(
        "functional_basis 2\n3 0\n0 1 0 1p0\n1 2 0 1p0 1 1p0\n"
        "2 3 0 1p0 1 1p0 2 1p0\n");
      const auto mapped = apply_working_basis(triangular, {"0", "1e200"},
                                              {{"0", "1", "1"}, 1}, bits);
      REQUIRE(mapped.at(0) == 1);
      REQUIRE(mapped.at(1) == 1);
    }
  for(const auto &column :
      {"1 1 0", "1 1 1 1p0 extra", "1 2 0 2p-1 0 1p0", "1 1 0 1p+"})
    {
      std::istringstream bad(
        std::string("functional_basis 2\n2 0.1\n0 1 0 1p0\n") + column);
      REQUIRE_THROWS(apply_working_basis(bad, {"3"}, working, 256));
    }
}

TEST_CASE("Basis sums retain the normalized component across batches")
{
  using namespace Sdpb;
  // Every row but the last sums (1 - 10^200) and 10^200 from
  // different batches. The unit survives only at the working precision.
  const size_t size = 257;
  SDP_Normalization working{std::vector<std::string>(size, "0"), 0};
  working.values.front() = working.values.back() = "1";
  std::vector<std::string> y(size - 1, "0");
  y.back() = "1e200";
  std::stringstream input;
  input << "functional_basis 2\n" << size << " 0\n0 " << size - 1;
  for(size_t i = 0; i + 1 < size; ++i)
    input << " " << i << " 1p0";
  for(size_t j = 1; j + 1 < size; ++j)
    input << "\n" << j << " 1 " << j << " 1p0";
  input << "\n" << size - 1 << " " << size;
  for(size_t i = 0; i < size; ++i)
    input << " " << i << " 1p0";
  const auto mapped = apply_working_basis(input, y, working, 256);
  REQUIRE(mapped.size() == size);
  for(size_t i = 0; i + 1 < size; ++i)
    REQUIRE(mapped[i] == 1);
}

TEST_CASE("z_normalization retains short decimals under cancellation")
{
  using namespace Sdpb;
  Scoped_Boost_Float_Precision solver_precision(256);
  std::istringstream input(R"({"normalization":["1","0.1"],"eliminated":0})");
  const auto n = read_normalization_stream(input);
  for(const unsigned exponent : {50, 200})
    {
      const auto z = z_normalization::z_entries(
        {"1e" + std::to_string(exponent)}, n.values, n.eliminated, 256);
      // 1 - 10^(exponent-1), computed directly in integer arithmetic.
      mpz_class power;
      mpz_ui_pow_ui(power.get_mpz_t(), 10, exponent - 1);
      const mpz_class expected = 1 - power;
      Scoped_Boost_Float_Precision check(5000);
      REQUIRE(abs(Boost_Float(z.at(0)) - Boost_Float(expected.get_str()))
              < ldexp(Boost_Float(1), -256));
    }
}

TEST_CASE("Sparse functional basis retains exact entries between solves")
{
  using namespace Sdpb;
  // The first row gives (1-y) + (1+2^-600)y. Rounding the coefficient
  // once at the first solve's precision would give 1 at the second solve.
  const mpz_class large = mpz_class(1) << 600;
  const mpz_class numerator = large + 1;
  const auto text = "functional_basis 2\n2 0\n0 1 0 1p0\n1 2 0 "
                    + numerator.get_str() + "p-600 1 1p0\n";
  std::istringstream input(text);
  const auto rows = read_basis_rows(input, 2);
  const SDP_Normalization working{{"1", "1"}, 0};
  for(const auto &y : {std::string("1"), large.get_str(), std::string("1")})
    {
      CAPTURE(y);
      const auto result = apply_working_basis(rows, {y}, working, 256);
      std::istringstream fresh(text);
      REQUIRE(result == apply_working_basis(fresh, {y}, working, 256));
      REQUIRE(result.at(0) == (y == "1" ? 1 : 2));
    }
}

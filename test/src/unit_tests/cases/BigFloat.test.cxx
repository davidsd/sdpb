#include "sdpb/sdpb_elemental/boost_serialization.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <iomanip>
#include <random>
#include <sstream>

namespace Sdpb
{
namespace
{
template <class Number> std::string printed(const Number &x)
{
  std::ostringstream out;
  out << std::setprecision(260) << x;
  return out.str();
}
template <class Number> std::vector<byte> saved(const Number &x)
{
  std::vector<byte> bytes(x.SerializedSize());
  x.Serialize(bytes.data());
  return bytes;
}
}

TEST_CASE("GMP scalar arithmetic and files agree with the converter",
          "[scalar]")
{
  std::mt19937_64 random(42);
  std::vector<std::string> inputs
    = {"0", "1", "-7", "1.23456789e-900", "-3.11e512"};
  for(int i = 0; i < 32; ++i)
    inputs.push_back(std::to_string(random()) + "." + std::to_string(random())
                     + "e-" + std::to_string(i * 7));
  for(const auto &text : inputs)
    {
      CAPTURE(text);
      const BigFloat x(text);
      const El::BigFloat y(text);
      REQUIRE(printed(x) == printed(y));
      REQUIRE(saved(x) == saved(y));
      const auto product = (x + 13) * (x - 23);
      const auto reference = (y + 13) * (y - 23);
      REQUIRE(printed(product) == printed(reference));
      REQUIRE(saved(product / 17) == saved(reference / 17));
      REQUIRE(saved(Sqrt(Abs(x))) == saved(El::Sqrt(El::Abs(y))));
      BigFloat read;
      read.Deserialize(saved(y).data());
      REQUIRE(read == x);
    }
  auto malformed = saved(BigFloat(1));
  std::fill(malformed.begin() + sizeof(int) + sizeof(mp_exp_t),
            malformed.end(), 0);
  BigFloat number(2);
  REQUIRE_THROWS(number.Deserialize(malformed.data()));
  REQUIRE(number == 2);
}

TEST_CASE("Both matrix types read the same binary block", "[scalar]")
{
  El::Matrix<El::BigFloat> from(2, 2, 3);
  for(int i = 0; i < 6; ++i)
    from.Buffer()[i] = i - 2;
  std::stringstream stream;
  {
    boost::archive::binary_oarchive out(stream);
    out << from;
  }
  Simple_Matrix<BigFloat> incoming;
  {
    boost::archive::binary_iarchive in(stream);
    set_archive_precision(in, gmp::Precision());
    in >> incoming;
  }
  REQUIRE(incoming.LDim() == 3);
  REQUIRE(incoming(1, 1) == 2);
  std::stringstream back;
  {
    boost::archive::binary_oarchive out(back);
    out << incoming;
  }
  REQUIRE(stream.str() == back.str());
  El::Matrix<El::BigFloat> round_trip;
  boost::archive::binary_iarchive in(back);
  in >> round_trip;
  for(int j = 0; j < 2; ++j)
    for(int i = 0; i < 2; ++i)
      REQUIRE(round_trip.Get(i, j) == from.Get(i, j));
}

TEST_CASE("File precision can exceed process precision", "[scalar]")
{
  const auto bits = gmp::Precision() + 256;
  BigFloat low(1, bits);
  low.gmp_float >>= bits - 8;
  const BigFloat expected = BigFloat(1, bits) + low;
  std::stringstream stream;
  {
    boost::archive::binary_oarchive out(stream);
    out << expected;
  }
  boost::archive::binary_iarchive in(stream);
  set_archive_precision(in, bits);
  BigFloat result;
  in >> result;
  REQUIRE(result.Precision() == bits);
  REQUIRE(result == expected);
  REQUIRE(result > 1);
  REQUIRE(BigFloat().Precision() == bits - 256);
}
}

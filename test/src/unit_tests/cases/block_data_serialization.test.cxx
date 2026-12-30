#include <catch2/catch_amalgamated.hpp>
#include <El.hpp>
#include <sstream>

#include "unit_tests/util/util.hxx"
#include "sdpb/pmp2sdp/Dual_Constraint_Group.hxx"
#include "sdpb/pmp2sdp/Block_File_Format.hxx"
#include "sdpb/pmp2sdp/write_block_data.hxx"
#include "sdpb/sdp_solve/SDP/read_block_data/Block_Data_Parse_Result.hxx"

namespace Sdpb
{
using Test_Util::random_bigfloat;
using Test_Util::random_matrix;
using Test_Util::random_vector;
using Test_Util::zero_matrix;
using Test_Util::REQUIRE_Equal::diff;

Block_Data_Parse_Result
parse_block_data(std::istream &block_stream, Block_File_Format format);

namespace
{
BigFloat sample()
{
  return BigFloat(Test_Util::random_bigfloat().gmp_float);
}

Simple_Matrix<BigFloat> sampled_matrix(size_t height, size_t width)
{
  Simple_Matrix<BigFloat> result(height, width);
  for(size_t j = 0; j < width; ++j)
    for(size_t i = 0; i < height; ++i)
      result(i, j) = sample();
  return result;
}

std::vector<BigFloat> sampled_vector(size_t size)
{
  std::vector<BigFloat> result(size);
  std::generate(result.begin(), result.end(), sample);
  return result;
}

Simple_Matrix<BigFloat> to_simple_matrix(const Matrix &matrix)
{
  Simple_Matrix<BigFloat> result(matrix.Height(), matrix.Width());
  for(size_t row = 0; row < result.Height(); ++row)
    for(size_t column = 0; column < result.Width(); ++column)
      result(row, column) = matrix.Get(row, column);
  return result;
}

Dual_Constraint_Group serialize_deserialize(const Dual_Constraint_Group &group,
                                            Block_File_Format format)
{
  std::stringstream ss;
  write_block_data(ss, group, format, gmp::Precision());

  Dual_Constraint_Group result;
  auto parse_result = parse_block_data(ss, format);
  result.constraint_matrix
    = Constraint_Matrix(to_simple_matrix(parse_result.B));
  result.constraint_constants = parse_result.c;
  result.bilinear_bases[0]
    = to_simple_matrix(parse_result.bilinear_bases_even);
  result.bilinear_bases[1] = to_simple_matrix(parse_result.bilinear_bases_odd);

  result.dim = group.dim;
  result.num_points = group.num_points;
  return result;
}

Simple_Matrix<BigFloat> dense(const Constraint_Matrix &B)
{
  Simple_Matrix<BigFloat> result(B.Height(), B.Width());
  for(size_t row = 0; row < result.Height(); ++row)
    for(size_t column = 0; column < result.Width(); ++column)
      result(row, column) = B(row, column);
  return result;
}

using Test_Util::REQUIRE_Equal::diff;
void diff(const Dual_Constraint_Group &a, const Dual_Constraint_Group &b)
{
  DIFF(a.dim, b.dim);
  DIFF(a.num_points, b.num_points);
  DIFF(dense(a.constraint_matrix), dense(b.constraint_matrix));
  DIFF(a.constraint_constants, b.constraint_constants);
  DIFF(a.bilinear_bases[0], b.bilinear_bases[0]);
  DIFF(a.bilinear_bases[1], b.bilinear_bases[1]);
}

// Dual_Constraint_Group with the same sizes as block_0 in integration test
// end-to-end_tests/SingletScalar_cT_test_nmax6/primal_dual_optimal
Dual_Constraint_Group random_group_from_singlet_scalar_block_0()
{
  Dual_Constraint_Group group;
  group.dim = 1;
  group.num_points = 24;
  int P = 24;
  int N = 20;
  group.constraint_matrix = Constraint_Matrix(sampled_matrix(P, N));
  group.constraint_constants = sampled_vector(P);
  group.bilinear_bases[0] = sampled_matrix(12, 24);
  group.bilinear_bases[1] = sampled_matrix(12, 24);
  return group;
}

// Dual_Constraint_Group with the same sizes as block_0 in integration test
// end-to-end_tests/SingletScalar_cT_test_nmax6/primal_dual_optimal
Dual_Constraint_Group zero_group_from_singlet_scalar_block_0()
{
  Dual_Constraint_Group group;
  group.dim = 1;
  group.num_points = 24;
  int P = 24;
  int N = 20;
  group.constraint_matrix = Constraint_Matrix(Simple_Matrix<BigFloat>(P, N));
  group.constraint_constants = std::vector<BigFloat>(P, 0);
  group.bilinear_bases[0] = Simple_Matrix<BigFloat>(12, 24);
  group.bilinear_bases[1] = Simple_Matrix<BigFloat>(12, 24);
  return group;
}
}

TEST_CASE("block_data serialization")
{
  // this test is purely single-process, thus testing at rank=0 is sufficient
  if(El::mpi::Rank() != 0)
    return;

  El::InitializeRandom(true);
  Dual_Constraint_Group group = random_group_from_singlet_scalar_block_0();
  Dual_Constraint_Group zero_group = zero_group_from_singlet_scalar_block_0();

  Block_File_Format format
    = GENERATE(Block_File_Format::bin, Block_File_Format::json);
  DYNAMIC_SECTION((format == Block_File_Format::bin ? ".bin" : ".json"))
  {
    auto other = serialize_deserialize(group, format);
    DIFF(group, other);
    other = serialize_deserialize(zero_group, format);
    DIFF(zero_group, other);
  }
}

// The matrix B of a block with zero polynomials holds only the samples of the
// others; the file has all entries.
TEST_CASE("block_data serialization of a matrix with zero segments")
{
  if(El::mpi::Rank() != 0)
    return;

  El::InitializeRandom(true);
  const int num_points = 3, num_pairs = 3, width = 4;
  const auto is_stored = [](const size_t pair, const size_t column) {
    return (pair + column) % 3 == 0;
  };
  Dual_Constraint_Group group;
  group.dim = 2;
  group.num_points = num_points;
  group.constraint_constants = sampled_vector(num_points * num_pairs);
  group.bilinear_bases[0] = sampled_matrix(2, num_points);
  group.bilinear_bases[1] = sampled_matrix(1, num_points);
  group.constraint_matrix
    = Constraint_Matrix(num_points, num_pairs, width, is_stored);
  auto expected = Simple_Matrix<BigFloat>(num_points * num_pairs, width);
  for(int pair = 0; pair < num_pairs; ++pair)
    for(int column = 0; column < width; ++column)
      {
        auto *const segment = group.constraint_matrix.segment(pair, column);
        CAPTURE(pair, column);
        REQUIRE((segment != nullptr) == is_stored(pair, column));
        if(segment == nullptr)
          continue;
        for(int k = 0; k < num_points; ++k)
          {
            segment[k] = sample();
            expected(pair * num_points + k, column) = segment[k];
          }
      }

  const auto format
    = GENERATE(Block_File_Format::bin, Block_File_Format::json);
  CAPTURE(format);
  const auto other = serialize_deserialize(group, format);
  DIFF(expected, dense(other.constraint_matrix));
  DIFF(group.constraint_constants, other.constraint_constants);
  DIFF(group.bilinear_bases[0], other.bilinear_bases[0]);
  DIFF(group.bilinear_bases[1], other.bilinear_bases[1]);
}

TEST_CASE("benchmark block_data write+parse", "[!benchmark]")
{
  // this test is purely single-process, thus testing at rank=0 is sufficient
  if(El::mpi::Rank() != 0)
    return;

  El::InitializeRandom(true);
  Dual_Constraint_Group group = random_group_from_singlet_scalar_block_0();
  Dual_Constraint_Group zero_group = zero_group_from_singlet_scalar_block_0();

  // Change constraint_matrix size to see how bin/json scales
  int B_width = GENERATE(20, 100, 1000, 10000);
  group.constraint_matrix = Constraint_Matrix(
    sampled_matrix(group.constraint_matrix.Height(), B_width));
  zero_group.constraint_matrix = Constraint_Matrix(
    Simple_Matrix<BigFloat>(zero_group.constraint_matrix.Height(), B_width));

  int total_count = 0;
  total_count += group.constraint_constants.size();
  total_count
    += group.constraint_matrix.Height() * group.constraint_matrix.Width();
  for(const auto &matrix : group.bilinear_bases)
    total_count += matrix.Height() * matrix.Width();

  DYNAMIC_SECTION(total_count << " BigFloats")
  {
    // We could put this benchmarks into different DYNAMIC_SECTION's,
    // using Block_File_Format format = GENERATE(bin, json);
    // But it would make output less concise
    BENCHMARK("write+parse bin zero")
    {
      return serialize_deserialize(zero_group, Block_File_Format::bin);
    };
    BENCHMARK("write+parse bin nonzero")
    {
      return serialize_deserialize(group, Block_File_Format::bin);
    };
    BENCHMARK("write+parse JSON zero")
    {
      return serialize_deserialize(zero_group, Block_File_Format::json);
    };
    BENCHMARK("write+parse JSON nonzero")
    {
      return serialize_deserialize(group, Block_File_Format::json);
    };
  }
}
}

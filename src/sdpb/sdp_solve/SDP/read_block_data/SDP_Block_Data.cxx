#include "SDP_Block_Data.hxx"

#include "Json_Block_Data_Parser.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/boost_serialization.hxx"

#include <boost/archive/binary_iarchive.hpp>
#include <rapidjson/istreamwrapper.h>
#include <rapidjson/reader.h>

namespace boost::serialization
{
// Reads what is written for a Simple_Matrix<BigFloat>. All entries go through
// one number: a number for each entry would be a small allocation, and
// what many threads free in small pieces hardly goes back to the system.
template <class Archive>
void serialize(Archive &ar, Sdpb::Matrix &matrix, unsigned)
{
  static_assert(Archive::is_loading::value);
  int height, width, stride;
  ar & height & width & stride;
  SDPB_ASSERT(height >= 0 && width >= 0 && stride >= height,
              "Invalid matrix dimensions in binary SDP");
  matrix = Sdpb::Matrix(height, width);
  Sdpb::BigFloat value;
  for(int column = 0; column < width; ++column)
    for(int row = 0; row < stride; ++row)
      {
        ar & value;
        if(row < height)
          matrix.Set(row, column, value);
      }
}
}
BOOST_CLASS_TRACKING(Sdpb::Matrix, boost::serialization::track_never)

namespace Sdpb
{
namespace
{
// Convert vec[N] to Matrix(N,1)
Matrix to_matrix(const std::vector<BigFloat> &input)
{
  Matrix result(input.size(), 1);
  for(size_t i = 0; i < input.size(); ++i)
    result.Set(i, 0, input[i]);
  return result;
}

// Block-diagonal matrix with dim copies of bilinear_bases
Matrix to_bases_block(const Matrix &bilinear_bases, const size_t dim)
{
  const int64_t height = bilinear_bases.Height();
  const int64_t width = bilinear_bases.Width();
  Matrix result(height * dim, width * dim);
  Zero(result);
  for(size_t i = 0; i < dim; ++i)
    Copy(bilinear_bases, View(result, i * height, i * width, height, width));
  return result;
}
}

// TODO move this code closer to Dual_Constraint_Group definition?
Block_Data_Parse_Result
parse_block_data(std::istream &block_stream, Block_File_Format format)
{
  Block_Data_Parse_Result result;
  if(format == Block_File_Format::bin)
    {
      // NB: this should match pmp2sdp/write_block_data.cxx
      boost::archive::binary_iarchive ar(block_stream);
      mp_bitcnt_t precision;
      ar >> precision;
      // Digits that this precision can't hold are dropped in to_matrix().
      // Missing digits would change the problem.
      SDPB_ASSERT(precision >= gmp::Precision(),
                  "The SDP was written with precision ", precision,
                  ", which is less than ", gmp::Precision());
      set_archive_precision(ar, precision);
      ar >> result.B;
      ar >> result.c;
      ar >> result.bilinear_bases_even;
      ar >> result.bilinear_bases_odd;
    }
  else if(format == Block_File_Format::json)
    {
      rapidjson::IStreamWrapper wrapper(block_stream);
      Json_Block_Data_Parser parser(
        [&result](Block_Data_Parse_Result &&block_data_parse_result) {
          result = std::move(block_data_parse_result);
        });
      rapidjson::Reader reader;
      reader.Parse(wrapper, parser);
    }
  else
    {
      SDPB_RUNTIME_ERROR("Unknown Block_File_Format: ", format);
    }
  return result;
}

SDP_Block
read_block(std::istream &block_stream, const Block_File_Format format)
{
  auto parse_result = parse_block_data(block_stream, format);
  return {std::move(parse_result.B),
          std::move(parse_result.c),
          {std::move(parse_result.bilinear_bases_even),
           std::move(parse_result.bilinear_bases_odd)}};
}

SDP_Block_Data::SDP_Block_Data(SDP_Block block, const size_t dim)
    : constraint_matrix(block.B),
      primal_objective_c(to_matrix(block.c)),
      bilinear_bases(std::move(block.bilinear_bases))
{
  for(const size_t parity : {0, 1})
    bases_blocks[parity] = to_bases_block(bilinear_bases[parity], dim);
}
}

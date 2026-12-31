#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>
#include <fstream>
#include <string>
#include <type_traits>

namespace Sdpb
{
// TMatrix is Matrix or a matrix with the same functions Height(), Width(),
// Get() and Set()
template <typename TMatrix>
void read_text_block(TMatrix &block, const std::filesystem::path &block_path)
{
  std::ifstream block_stream(block_path);
  if(!block_stream)
    {
      SDPB_RUNTIME_ERROR("Unable to open checkpoint file: ", block_path);
    }
  int64_t file_height, file_width;
  block_stream >> file_height >> file_width;
  if(!block_stream.good())
    {
      SDPB_RUNTIME_ERROR("Corrupted header in file: ", block_path);
    }
  SDPB_ASSERT(file_height == block.Height() && file_width == block.Width(),
              "Incompatible checkpoint file: ", block_path,
              ":  Expected dimensions (", block.Height(), ",", block.Width(),
              "), but found (", file_height, ",", file_width, ")");

  // Matrix::Set truncates. Round the decimal once at the matrix width
  // before copying it through GMP, including a possible partial top limb.
  Boost_Float rounded;
  if constexpr(std::is_same_v<TMatrix, Matrix>)
    mpfr_set_prec(rounded.backend().data(), GMP_NUMB_BITS * block.num_words());
  std::string element;
  for(int64_t row = 0; row < file_height; ++row)
    for(int64_t column = 0; column < file_width; ++column)
      {
        SDPB_ASSERT(block_stream >> element, "Missing entry (", row, ",",
                    column, ") in ", block_path);
        if constexpr(std::is_same_v<TMatrix, Matrix>)
          {
            auto &x = rounded.backend().data();
            SDPB_ASSERT(mpfr_set_str(x, element.c_str(), 10, MPFR_RNDN) == 0
                          && mpfr_number_p(x),
                        "Invalid number in ", block_path, ": ", element);
            BigFloat value(0, mpfr_get_prec(x) + GMP_NUMB_BITS);
            SDPB_ASSERT_EQUAL(
              mpfr_get_f(value.gmp_float.get_mpf_t(), x, MPFR_RNDN), 0);
            block.Set(row, column, value);
          }
        else
          {
            using Number = std::decay_t<decltype(block.Get(0, 0))>;
            block.Set(row, column, Number(element));
          }
      }
  SDPB_ASSERT(!(block_stream >> element) && block_stream.eof()
                && !block_stream.bad(),
              "Corrupted or extra data in file: ", block_path);
}

template <typename TMatrix>
void read_text_block(TMatrix &block,
                     const std::filesystem::path &block_directory,
                     const std::string &prefix, const size_t &block_index)
{
  read_text_block(block, block_directory
                           / (prefix + std::to_string(block_index) + ".txt"));
}
}

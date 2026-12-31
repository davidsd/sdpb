#pragma once

#include "Block_Data_Parse_Result.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/Abstract_Json_Object_Parser.hxx"
#include "sdpb/sdpb_util/json/Json_Float_Parser.hxx"
#include "sdpb/sdpb_util/json/Json_Vector_Parser.hxx"

#include <functional>
#include <utility>
#include <vector>

namespace Sdpb
{
using namespace std::string_literals;

// Parses a JSON array of rows. Only the numbers of one row are BigFloats at a
// time. Each of them has memory of its own, and threads that ask for many
// small pieces of memory without giving any back wait for each other.
class Json_Rows_Parser final
    : public Abstract_Json_Vector_Parser<
        Matrix, Json_Vector_Parser<Json_BigFloat_Parser>>
{
  std::vector<Matrix> rows;

public:
  explicit Json_Rows_Parser(const std::function<void(Matrix &&)> &on_parsed)
      : Abstract_Json_Vector_Parser(false, on_parsed, [] {})
  {}

private:
  void on_element_parsed(std::vector<BigFloat> &&row, size_t index) override
  {
    SDPB_ASSERT_EQUAL(index, rows.size());
    SDPB_ASSERT(rows.empty() || int64_t(row.size()) == rows.front().Width(),
                "Row ", index, " has ", row.size(), " elements, expected ",
                rows.front().Width());
    auto &result = rows.emplace_back(1, row.size());
    for(size_t j = 0; j < row.size(); ++j)
      result.Set(0, j, row[j]);
  }
  void clear_result() override { rows.clear(); }
  Matrix get_result() override
  {
    Matrix result(rows.size(), rows.empty() ? 0 : rows.front().Width());
    for(size_t i = 0; i < rows.size(); ++i)
      Copy(rows[i], View(result, i, 0, 1, result.Width()));
    return result;
  }
};

struct Json_Block_Data_Parser final
    : Abstract_Json_Object_Parser<Block_Data_Parse_Result>
{
private:
  Block_Data_Parse_Result result;

  Json_Vector_Parser<Json_BigFloat_Parser> c_parser;
  Json_Rows_Parser B_parser;
  Json_Rows_Parser bilinear_bases_even_parser;
  Json_Rows_Parser bilinear_bases_odd_parser;

  // Abstract_Json_Object_Parser implementation
public:
  Block_Data_Parse_Result get_result() override { return std::move(result); }

protected:
  Abstract_Json_Reader_Handler &element_parser(const std::string &key) override
  {
    if(key == "c")
      return c_parser;
    if(key == "B")
      return B_parser;
    if(key == "bilinear_bases_even")
      return bilinear_bases_even_parser;
    if(key == "bilinear_bases_odd")
      return bilinear_bases_odd_parser;
    SDPB_RUNTIME_ERROR("Unknown key: '", key, "'");
  }

public:
  void reset_element_parsers(bool skip) override
  {
    c_parser.reset(skip);
    B_parser.reset(skip);
    bilinear_bases_even_parser.reset(skip);
    bilinear_bases_odd_parser.reset(skip);
  }
  void clear_result() override { result.clear(); }

public:
  explicit Json_Block_Data_Parser(
    const std::function<void(Block_Data_Parse_Result &&)> &on_parsed)
      : Abstract_Json_Object_Parser(false, on_parsed, [] {}),
        c_parser(false,
                 [this](std::vector<BigFloat> &&c) {
                   this->result.c = std::move(c);
                 }),
        B_parser([this](Matrix &&B) { this->result.B = std::move(B); }),
        bilinear_bases_even_parser([this](Matrix &&bilinear_bases_even) {
          this->result.bilinear_bases_even = std::move(bilinear_bases_even);
        }),
        bilinear_bases_odd_parser([this](Matrix &&bilinear_bases_odd) {
          // See #124 sdpb fails to parse block_data with empty bilinear_bases_odd
          if(bilinear_bases_odd.Width() == 0)
            {
              bilinear_bases_odd = Matrix(bilinear_bases_odd.Height(), 1);
              Zero(bilinear_bases_odd);
            }
          this->result.bilinear_bases_odd = std::move(bilinear_bases_odd);
        })
  {}
};
}

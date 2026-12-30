#pragma once

#include "Json_Vector_Parser.hxx"
#include "sdpb/sdpb_util/Simple_Matrix.hxx"

#include <vector>

namespace Sdpb
{
// Parses JSON array of arrays into Simple_Matrix<T> (row by row),
// each element T is parsed with TElementParser
template <class TMatrixElementParser>
class Json_Matrix_Parser final
    : public Abstract_Json_Vector_Parser<
        Simple_Matrix<typename TMatrixElementParser::value_type>,
        Json_Vector_Parser<TMatrixElementParser>>
{
public:
  virtual ~Json_Matrix_Parser() = default;
  using base_type = Abstract_Json_Vector_Parser<
    Simple_Matrix<typename TMatrixElementParser::value_type>,
    Json_Vector_Parser<TMatrixElementParser>>;
  // std::vector<T>
  using element_type = typename base_type::element_type;
  // Simple_Matrix<T>
  using value_type = Simple_Matrix<typename TMatrixElementParser::value_type>;

private:
  // std::vector<std::vector<T>>, to be converted to Simple_Matrix<T>
  std::vector<typename base_type::element_type> elements;

public:
  Json_Matrix_Parser(
    const bool skip, const std::function<void(value_type &&)> &on_parsed,
    const std::function<void()> &on_skipped = [] {})
      : base_type(skip, on_parsed, on_skipped)
  {}

  // Parsed single row
  void on_element_parsed(element_type &&value, size_t index) override
  {
    SDPB_ASSERT_EQUAL(index, elements.size());
    elements.push_back(std::move(value));
  }

private:
  void clear_result() override { elements.clear(); }
  value_type get_result() override { return value_type(elements); }
};
}

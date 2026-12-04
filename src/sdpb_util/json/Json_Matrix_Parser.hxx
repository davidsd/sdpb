#pragma once

#include "Json_Vector_Parser.hxx"
#include "sdpb_util/to_matrix.hxx"

#include <El.hpp>

#include <vector>

// Parses JSON array of arrays into El::Matrix<T> (row by row),
// each element T is parsed with TElementParser
template <class TMatrixElementParser>
class Json_Matrix_Parser final
    : public Abstract_Json_Vector_Parser<
        El::Matrix<typename TMatrixElementParser::value_type>,
        Json_Vector_Parser<TMatrixElementParser>>
{
public:
  virtual ~Json_Matrix_Parser() = default;
  using base_type = Abstract_Json_Vector_Parser<
    El::Matrix<typename TMatrixElementParser::value_type>,
    Json_Vector_Parser<TMatrixElementParser>>;
  // std::vector<T>
  using element_type = typename base_type::element_type;
  // El::Matrix<T>
  using value_type = El::Matrix<typename TMatrixElementParser::value_type>;

private:
  // std::vector<std::vector<T>>, to be converted to El::Matrix<T>
  std::vector<typename base_type::element_type> elements;
  // With a known height (presize()), each row is moved into
  // `result` as it is parsed (move assignment of a BigFloat is a swap) and
  // freed, instead of keeping every row and copying them all at the end:
  // one copy of the matrix while parsing instead of two
  El::Int presized_height = 0;
  value_type result;
  El::Int rows_moved = 0;

public:
  Json_Matrix_Parser(
    const bool skip, const std::function<void(value_type &&)> &on_parsed,
    const std::function<void()> &on_skipped = [] {})
      : base_type(skip, on_parsed, on_skipped)
  {}

  // The matrix's height, if known before parsing (0 = unknown)
  void presize(const El::Int height) { presized_height = height; }

  // Parsed single row
  void on_element_parsed(element_type &&value, size_t index) override
  {
    if(presized_height > 0)
      {
        ASSERT_EQUAL(El::Int(index), rows_moved);
        ASSERT(El::Int(index) < presized_height, "matrix has more than ",
               presized_height, " rows");
        if(index == 0)
          result.Resize(presized_height, value.size());
        ASSERT_EQUAL(El::Int(value.size()), result.Width());
        for(size_t j = 0; j < value.size(); ++j)
          result(index, j) = std::move(value[j]);
        ++rows_moved;
        element_type().swap(value);
        return;
      }
    ASSERT_EQUAL(index, elements.size());
    elements.push_back(std::move(value));
  }

private:
  void clear_result() override
  {
    elements.clear();
    result.Empty();
    rows_moved = 0;
  }
  value_type get_result() override
  {
    if(presized_height > 0)
      {
        ASSERT(rows_moved == 0 || rows_moved == presized_height,
               "matrix has ", rows_moved, " rows, expected ",
               presized_height);
        rows_moved = 0;
        return std::move(result);
      }
    return to_matrix(elements);
  }
};

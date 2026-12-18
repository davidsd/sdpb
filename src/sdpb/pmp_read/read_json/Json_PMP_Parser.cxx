#include "Json_PMP_Parser.hxx"
#include "sdpb/sdpb_util/json/Vector_Parse_Result_With_Skip.hxx"

namespace Sdpb
{
Json_PMP_Parser::Json_PMP_Parser(
  const int64_t max_num_poles, bool should_parse_objective,
  bool should_parse_normalization,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix,
  const std::function<void(value_type &&result)> &on_parsed)
    : Abstract_Json_Object_Parser(false, on_parsed, [] {}),
      objective_parser(!should_parse_objective,
                       [this](std::vector<El::BigFloat> &&result) {
                         this->result.objective = std::move(result);
                       }),
      normalization_parser(!should_parse_normalization,
                           // accept normalization vector:
                           [this](std::vector<El::BigFloat> &&result) {
                             this->result.normalization = std::move(result);
                           }),
      matrices_parser(
        // don't skip matrices array:
        false,
        // accept matrix
        [this](
          Vector_Parse_Result_With_Skip<Polynomial_Vector_Matrix> &&result) {
          this->result.num_matrices = result.num_elements;
          SDPB_ASSERT_EQUAL(result.indices.size(), result.parsed_elements.size());
          for(size_t i = 0; i < result.indices.size(); ++i)
            {
              this->result.parsed_matrices.emplace(
                result.indices.at(i), std::move(result.parsed_elements.at(i)));
            }
        },
        [] {
          SDPB_LOGIC_ERROR(
            R"(Skipping "PositiveMatrixWithPrefactorArray" not allowed)");
        },
        // Skip some matrices according to their indices:
        [&should_parse_matrix](size_t index) {
          return !should_parse_matrix(index);
        },
        max_num_poles)
{}
Abstract_Json_Reader_Handler &
Json_PMP_Parser::element_parser(const std::string &key)
{
  if(key == "objective")
    return objective_parser;
  if(key == "normalization")
    return normalization_parser;
  if(key == "PositiveMatrixWithPrefactorArray")
    return matrices_parser;
  SDPB_RUNTIME_ERROR("Json_PMP_Parser: Unexpected key=", key);
}
void Json_PMP_Parser::clear_result()
{
  result.objective.reset();
  result.normalization.reset();
  result.num_matrices = 0;
  result.parsed_matrices.clear();
}
Json_PMP_Parser::value_type Json_PMP_Parser::get_result()
{ return std::move(result); }
void Json_PMP_Parser::reset_element_parsers(const bool skip)
{
  objective_parser.reset(skip);
  normalization_parser.reset(skip);
  matrices_parser.reset(skip);
}
}

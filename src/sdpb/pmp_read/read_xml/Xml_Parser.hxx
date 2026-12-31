#pragma once

#include "Xml_Polynomial_Vector_Matrix_State.hxx"

namespace Sdpb
{
using namespace std::string_literals;
class Xml_Parser
{
public:
  std::string sdp_name = "sdp";
  bool inside_sdp = false, finished_objective = false,
       finished_polynomial_vector_matrices = false;

  Vector_State<Number_State<BigFloat>> objective_state;
  Vector_State<Xml_Polynomial_Vector_Matrix_State>
    polynomial_vector_matrices_state;

  // libxml still checks the entire document. Only the owner feeds a
  // matrix's contents to the numeric parser.
  const std::function<bool()> parse_next_matrix;
  size_t skipped_depth = 0;

  Xml_Parser(const std::function<bool()> &parse_next_matrix,
             const std::function<void(Xml_Polynomial_Vector_Matrix_State &)>
               &process_matrix)
      : objective_state({"objective"s, "elt"s}),
        polynomial_vector_matrices_state(
          {"polynomialVectorMatrices"s, "polynomialVectorMatrix"s},
          process_matrix),
        parse_next_matrix(parse_next_matrix)
  {}

  void on_start_element(const std::string &element_name);
  void on_end_element(const std::string &element_name);
  void on_characters(const xmlChar *characters, int length);
};
}

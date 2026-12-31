// See the manual for a description of the correct XML input format.

#include "Xml_Parser.hxx"
#include "sdpb/pmp_read/PMP_Source.hxx"

#include <filesystem>
#include <sstream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
void start_element_callback(void *user_data, const xmlChar *name,
                            const xmlChar **)
{
  Xml_Parser *input_parser = static_cast<Xml_Parser *>(user_data);
  auto &array = input_parser->polynomial_vector_matrices_state;
  if(input_parser->skipped_depth != 0)
    ++input_parser->skipped_depth;
  else if(array.inside && !array.element_state.inside
          && array.element_state.name == reinterpret_cast<const char *>(name)
          && !input_parser->parse_next_matrix())
    input_parser->skipped_depth = 1;
  else
    input_parser->on_start_element(reinterpret_cast<const char *>(name));
}

void end_element_callback(void *user_data, const xmlChar *name)
{
  Xml_Parser *input_parser = static_cast<Xml_Parser *>(user_data);
  if(input_parser->skipped_depth != 0)
    --input_parser->skipped_depth;
  else
    input_parser->on_end_element(reinterpret_cast<const char *>(name));
}

void characters_callback(void *user_data, const xmlChar *characters,
                         int length)
{
  Xml_Parser *input_parser = static_cast<Xml_Parser *>(user_data);
  if(input_parser->skipped_depth == 0)
    input_parser->on_characters(characters, length);
}

void warning_callback(void *, const char *msg, ...)
{
  va_list args;
  va_start(args, msg);
  vprintf(msg, args);
  va_end(args);
}

void error_callback(void *, const char *msg, ...)
{
  va_list args;
  va_start(args, msg);
  vprintf(msg, args);
  va_end(args);
  SDPB_RUNTIME_ERROR("Invalid Input file");
}
}

PMP_Read_Result
read_xml(const std::filesystem::path &input_file,
         const std::function<bool(size_t matrix_index)> &should_parse_matrix)
{
  LIBXML_TEST_VERSION;

  PMP_Read_Result result;

  // Count every matrix on entry, including those read by other ranks.
  auto parse_next_matrix
    = [&] { return should_parse_matrix(result.num_blocks++); };
  auto process_matrix = [&](Xml_Polynomial_Vector_Matrix_State &matrix_state) {
    const size_t index = result.num_blocks - 1;
    // The parser reuses its state across matrices. Only the text collected
    // since this matrix opened belongs to it, even when a tag is missing.
    const auto dimension
      = [index](const std::string &tag, const std::string &text) {
          std::istringstream input(text);
          int value;
          char extra;
          if(!(input >> value) || value <= 0 || input >> extra)
            SDPB_RUNTIME_ERROR("polynomialVectorMatrix[", index,
                               "] needs a positive integer <", tag, ">, got '",
                               text, "'");
          return size_t(value);
        };
    const size_t rows
      = dimension(matrix_state.rows_name, matrix_state.rows_string);
    const size_t cols
      = dimension(matrix_state.columns_name, matrix_state.columns_string);
    const size_t count = matrix_state.elements_state.value.size();
    if(rows != cols || count / rows != cols || count % rows != 0)
      SDPB_RUNTIME_ERROR("polynomialVectorMatrix[", index,
                         "] must be square with one "
                         "polynomialVector per entry, got ",
                         rows, " by ", cols, " with ", count,
                         " polynomialVectors");
    Simple_Matrix<Polynomial_Vector> poly_vectors(rows, cols);

    auto elt = matrix_state.elements_state.value.begin();
    for(size_t i = 0; i < rows; ++i)
      for(size_t j = 0; j < cols; ++j)
        {
          swap(poly_vectors(i, j), *elt++);
        }

    std::array<Polynomial_Vector, 2> bilinear_basis;
    swap(bilinear_basis[0], matrix_state.bilinear_basis_state.value);
    bilinear_basis[1] = bilinear_basis[0];

    PMP_Block block;
    block.polynomials = std::move(poly_vectors);
    block.sample_points = std::move(matrix_state.sample_points_state.value);
    block.sample_scalings
      = std::move(matrix_state.sample_scalings_state.value);
    block.bilinear_basis = std::move(bilinear_basis);
    result.blocks.emplace(index, std::move(block));
  };
  Xml_Parser input_parser(parse_next_matrix, process_matrix);

  xmlSAXHandler xml_handlers;
  // This feels unclean.
  memset(&xml_handlers, 0, sizeof(xml_handlers));
  xml_handlers.startElement = start_element_callback;
  xml_handlers.endElement = end_element_callback;
  xml_handlers.characters = characters_callback;
  xml_handlers.warning = warning_callback;
  xml_handlers.error = error_callback;

  if(xmlSAXUserParseFile(&xml_handlers, &input_parser, input_file.c_str()) < 0)
    {
      SDPB_RUNTIME_ERROR("Unable to parse input file: ", input_file);
    }

  // Overwrite the objective with whatever is in the last file
  // that has an objective, but polynomial_vector_matrices get
  // appended.
  auto iterator(input_parser.objective_state.value.begin()),
    end(input_parser.objective_state.value.end());
  if(iterator != end)
    {
      result.objective.emplace(iterator, end);
    }
  return result;
}
}

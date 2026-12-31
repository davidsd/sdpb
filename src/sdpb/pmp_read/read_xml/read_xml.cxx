// See the manual for a description of the correct XML input format.

#include "Xml_Parser.hxx"
#include "sdpb/pmp_read/PMP_Source.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
void start_element_callback(void *user_data, const xmlChar *name,
                            const xmlChar **)
{
  Xml_Parser *input_parser = static_cast<Xml_Parser *>(user_data);
  input_parser->on_start_element(reinterpret_cast<const char *>(name));
}

void end_element_callback(void *user_data, const xmlChar *name)
{
  Xml_Parser *input_parser = static_cast<Xml_Parser *>(user_data);
  input_parser->on_end_element(reinterpret_cast<const char *>(name));
}

void
characters_callback(void *user_data, const xmlChar *characters, int length)
{
  Xml_Parser *input_parser = static_cast<Xml_Parser *>(user_data);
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

  result.num_blocks = 0;
  // TODO this is ugly, we should keep track of matrix index inside parser
  // and skip matrices that we don't need.
  // NB: should be called only once for each matrix index,
  // otherwise num_blocks will be incorrect!
  // Currently it is called in Xml_Polynomial_Vector_Matrix_State.xml_on_end_element()
  auto process_matrix = [&should_parse_matrix, &result, &input_file](
                          Xml_Polynomial_Vector_Matrix_State &matrix_state) {
    // num_blocks equals to current matrix index
    auto index = result.num_blocks;
    if(should_parse_matrix(index))
      {
        const auto num_elements = matrix_state.elements_state.value.size();
        SDPB_ASSERT(matrix_state.rows > 0 && matrix_state.cols > 0
                      && num_elements
                           == static_cast<size_t>(matrix_state.rows)
                                * matrix_state.cols,
                    "polynomialVectorMatrix[", index, "] in ", input_file,
                    " needs positive <rows> and <cols>, and rows*cols "
                    "polynomialVectors in <elements>: ",
                    SDPB_DEBUG_STRING(matrix_state.rows),
                    SDPB_DEBUG_STRING(matrix_state.cols),
                    SDPB_DEBUG_STRING(num_elements));
        Simple_Matrix<Polynomial_Vector> poly_vectors(matrix_state.rows,
                                                      matrix_state.cols);

        auto elt = matrix_state.elements_state.value.begin();
        for(int i = 0; i < poly_vectors.Height(); ++i)
          for(int j = 0; j < poly_vectors.Width(); ++j)
            {
              swap(poly_vectors(i, j), *elt++);
            }

        std::array<Polynomial_Vector, 2> bilinear_basis;
        swap(bilinear_basis[0], matrix_state.bilinear_basis_state.value);
        bilinear_basis[1] = bilinear_basis[0];

        PMP_Block block;
        block.polynomials = std::move(poly_vectors);
        block.sample_points
          = std::move(matrix_state.sample_points_state.value);
        block.sample_scalings
          = std::move(matrix_state.sample_scalings_state.value);
        block.bilinear_basis = std::move(bilinear_basis);
        result.blocks.emplace(index, std::move(block));
      }
    ++result.num_blocks;
  };
  Xml_Parser input_parser(process_matrix);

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

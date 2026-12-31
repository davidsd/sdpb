#include "sdpb/pmp_read/PMP_Source.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <El.hpp>

#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

namespace Sdpb
{
PMP_Read_Result
read_xml(const std::filesystem::path &input_file,
         const std::function<bool(size_t matrix_index)> &should_parse_matrix);

namespace
{
// An XML file, removed at the end. Each matrix has the given text in place of
// <rows> and <cols>, and one element, the constant polynomial 7.
class Xml_File
{
public:
  explicit Xml_File(const std::vector<std::string> &dimensions)
      : path(std::filesystem::temp_directory_path()
             / ("sdpb-read-xml-" + std::to_string(getpid()) + ".xml"))
  {
    std::ofstream os(path);
    os << "<sdp><polynomialVectorMatrices>";
    for(const auto &rows_and_cols : dimensions)
      os << "<polynomialVectorMatrix>" << rows_and_cols
         << "<elements><polynomialVector><polynomial><coeff>7</coeff>"
            "</polynomial></polynomialVector></elements>"
            "<samplePoints><elt>0</elt></samplePoints>"
            "<sampleScalings><elt>1</elt></sampleScalings>"
            "<bilinearBasis><polynomial><coeff>1</coeff></polynomial>"
            "</bilinearBasis></polynomialVectorMatrix>";
    os << "</polynomialVectorMatrices></sdp>";
    REQUIRE(os.good());
  }
  ~Xml_File() { std::filesystem::remove(path); }
  Xml_File(const Xml_File &) = delete;
  Xml_File &operator=(const Xml_File &) = delete;

  PMP_Read_Result read() const
  {
    return read_xml(path, [](size_t) { return true; });
  }

private:
  const std::filesystem::path path;
};
}

TEST_CASE("read_xml: size of a matrix")
{
  if(El::mpi::Rank() != 0)
    return;
  const std::string one_by_one = "<rows>1</rows><cols>1</cols>";

  SECTION("Valid")
  {
    const auto result = Xml_File({one_by_one, one_by_one}).read();
    REQUIRE(result.num_blocks == 2);
    for(const size_t index : {0, 1})
      {
        const auto &polynomials = result.blocks.at(index).polynomials;
        REQUIRE(polynomials.Height() == 1);
        REQUIRE(polynomials.Width() == 1);
        REQUIRE(polynomials(0, 0).at(0).coefficients.at(0) == El::BigFloat(7));
      }
  }
  SECTION("Missing, or different from the number of elements")
  {
    const std::string dimensions = GENERATE(
      "", "<rows>1</rows>", "<cols>1</cols>", "<rows>2</rows><cols>2</cols>",
      "<rows>-1</rows><cols>-1</cols>");
    CAPTURE(dimensions);
    // The first matrix is valid. The second one must not take its size.
    REQUIRE_THROWS_WITH(
      Xml_File({one_by_one, dimensions}).read(),
      Catch::Matchers::ContainsSubstring("polynomialVectorMatrix[1]"));
  }
}
}

#include "sdpb/pmp_read/PMP_Source.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <catch2/catch_amalgamated.hpp>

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
struct Xml_Matrix
{
  std::string dimensions;
  std::string value;
};

// An XML file with one polynomial for each matrix, a constant
class Xml_File
{
public:
  explicit Xml_File(const std::vector<Xml_Matrix> &matrices)
      : path(std::filesystem::temp_directory_path()
             / ("sdpb-read-xml-" + std::to_string(getpid()) + ".xml"))
  {
    std::ofstream os(path);
    os << "<sdp><polynomialVectorMatrices>";
    for(const auto &matrix : matrices)
      os << "<polynomialVectorMatrix>" << matrix.dimensions
         << "<elements><polynomialVector><polynomial><coeff>" << matrix.value
         << "</coeff></polynomial></polynomialVector></elements>"
            "<samplePoints><elt>0</elt></samplePoints>"
            "<sampleScalings><elt>1</elt></sampleScalings>"
            "<bilinearBasis><polynomial><coeff>1</coeff></polynomial>"
            "</bilinearBasis></polynomialVectorMatrix>";
    os << "</polynomialVectorMatrices></sdp>";
  }
  ~Xml_File() { std::filesystem::remove(path); }
  Xml_File(const Xml_File &) = delete;
  Xml_File &operator=(const Xml_File &) = delete;

  const std::filesystem::path path;
};
const std::string one_by_one = "<rows>1</rows><cols>1</cols>";
}

TEST_CASE("read_xml")
{
  if(mpi::Rank() != 0)
    return;

  SECTION("the numbers of other matrices are not read")
  {
    const Xml_File file(
      {{one_by_one, "bad"}, {one_by_one, "7"}, {one_by_one, "bad"}});
    const auto read_one = [&](const size_t wanted) {
      return read_xml(file.path,
                      [=](const size_t index) { return index == wanted; });
    };
    const auto result = read_one(1);
    REQUIRE(result.num_blocks == 3);
    REQUIRE(result.blocks.size() == 1);
    REQUIRE(result.blocks.at(1).polynomials(0, 0).at(0).coefficients.at(0)
            == BigFloat(7));
    REQUIRE_THROWS(read_one(0));
    REQUIRE_THROWS(read_one(2));
  }
  SECTION("a matrix whose dimensions don't fit")
  {
    const std::string dimensions = GENERATE(
      "", "<rows>1</rows>", "<cols>1</cols>", "<rows>2</rows><cols>2</cols>");
    CAPTURE(dimensions);
    const Xml_File file(
      {{one_by_one, "8"}, {one_by_one, "8"}, {dimensions, "8"}});
    // The index in the message counts the matrix that is not read
    REQUIRE_THROWS_WITH(
      read_xml(file.path, [](const size_t index) { return index != 0; }),
      Catch::Matchers::ContainsSubstring("polynomialVectorMatrix[2]"));
  }
}
}

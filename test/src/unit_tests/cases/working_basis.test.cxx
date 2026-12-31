// The basis of the functional that pmp2sdp --workingBasisPrecision makes

#include "sdpb/pmp2sdp/Pmp2sdp_Parameters.hxx"
#include "sdpb/pmp2sdp/working_basis/Working_Basis.hxx"
#include "sdpb/pmp2sdp/working_basis/Working_Basis_Maker.hxx"
#include "sdpb/pmp2sdp/working_basis/change_basis.hxx"
#include "sdpb/pmp2sdp/working_basis/component_classes.hxx"
#include "sdpb/pmp2sdp/working_basis/gram_term.hxx"
#include "sdpb/pmp2sdp/Precision_Scope.hxx"
#include "sdpb/matrix/resources.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"
#include "unit_tests/util/util.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <unistd.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace Sdpb
{
namespace
{
namespace fs = std::filesystem;

// Removed at the end of the test
struct Temporary_File
{
  fs::path path = fs::temp_directory_path()
                  / ("sdpb-working-basis-" + std::to_string(getpid()));
  ~Temporary_File() { fs::remove(path); }
};

std::vector<std::vector<size_t>>
components(const std::vector<Component_Class> &classes)
{
  std::vector<std::vector<size_t>> result;
  for(const auto &component_class : classes)
    result.push_back(component_class.components);
  return result;
}

Working_Basis example_basis()
{
  Working_Basis basis;
  basis.columns = {{{0, BigFloat(1) / 3}},
                   {{0, BigFloat(-7)}, {2, BigFloat("1e-200") / 7}},
                   {{1, BigFloat("1e150") / 9}}};
  basis.expected_digits_lost = 12.5;
  return basis;
}
}

TEST_CASE("component classes")
{
  const auto entries = [](const std::vector<size_t> &pairs) {
    std::vector<Block_Entry> result;
    for(const auto pair : pairs)
      result.push_back(to_block_entry(pair / 10, pair % 10));
    return result;
  };
  SECTION("disjoint or nested entries make classes of their own")
  {
    const auto classes
      = make_component_classes({entries({0, 1, 2}), entries({3}), entries({1}),
                                entries({0, 1, 2}), entries({1})});
    REQUIRE(components(classes)
            == std::vector<std::vector<size_t>>{{1}, {2, 4}, {0, 3}});
    REQUIRE(components_below(classes, 0).empty());
    REQUIRE(components_below(classes, 1).empty());
    REQUIRE(components_below(classes, 2) == std::vector<size_t>{2, 4});
  }
  SECTION("entries that overlap otherwise are made one class")
  {
    // The union of the first two then overlaps the third
    const auto classes = make_component_classes(
      {entries({0, 1}), entries({1, 2}), entries({2, 13}), entries({24})});
    REQUIRE(components(classes)
            == std::vector<std::vector<size_t>>{{3}, {0, 1, 2}});
    REQUIRE(classes[1].entries == entries({0, 1, 2, 13}));
  }
  SECTION("a component that is zero everywhere")
  {
    const auto classes = make_component_classes({entries({0}), entries({})});
    REQUIRE(components(classes) == std::vector<std::vector<size_t>>{{1}, {0}});
    REQUIRE(components_below(classes, 1) == std::vector<size_t>{1});
  }
}

// Check the solve and the product against scalar substitution and dot products.
TEST_CASE("a term of the Gram matrix")
{
  if(mpi::Rank() != 0)
    return;
  const int n = 5, size = GENERATE(1, 2, 40);
  const BigFloat weight(GENERATE(1, 2, 3));
  const size_t num_threads = GENERATE(1, 3);
  CAPTURE(size, weight, num_threads);
  const Thread_Limit thread_limit(num_threads);
  Simple_Matrix<BigFloat> L(n, n), expected(n, size);
  for(int j = 0; j < n; ++j)
    for(int i = j; i < n; ++i)
      L(i, j) = BigFloat(i == j ? 10 + i : i - 3 * j) / 7;
  Matrix H(n, n), P(n, size);
  for(int j = 0; j < n; ++j)
    for(int i = 0; i < n; ++i)
      {
        BigFloat h = 0;
        for(int k = 0; k < n; ++k)
          h += L(i, k) * L(j, k);
        H.Set(i, j, h);
      }
  for(int j = 0; j < size; ++j)
    for(int i = 0; i < n; ++i)
      {
        auto &x = expected(i, j);
        x = BigFloat((i + 2) * (j + 3) % 11 - 5) / (3 + i + j);
        P.Set(i, j, x);
        for(int k = 0; k < i; ++k)
          x -= L(i, k) * expected(k, j);
        x /= L(i, i);
      }
  const Cholesky_Factor factor(H, Cholesky_Factor::Prepare::step_length);
  Matrix term(size, size);
  Zero(term);
  add_gram_term(factor, weight, P, term);
  REQUIRE(term.Height() == size);
  REQUIRE(term.Width() == size);
  const double tolerance = 32 - static_cast<double>(gmp::Precision());
  for(int j = 0; j < size; ++j)
    {
      for(int i = 0; i < n; ++i)
        REQUIRE(log2_abs(P.Get(i, j) - expected(i, j)) < tolerance);
      for(int i = 0; i < size; ++i)
        {
          CAPTURE(i, j);
          BigFloat dot = 0;
          if(i <= j)
            for(int k = 0; k < n; ++k)
              dot += expected(k, i) * expected(k, j);
          REQUIRE(log2_abs(term.Get(i, j) - weight * dot) < tolerance);
        }
    }
}

// Components 0 and 1 have entries {0,1} and {1,2}. Merging them gives
// exactly the entries of 2. Components 3 and 4 are disjoint descendants,
// and 5 is in another family. No class may omit a term of the Gram matrix.
TEST_CASE("working basis on overlapping and equal sets of entries")
{
  const Thread_Limit limit(1);
  const Temporary_File file;
  const Simple_Matrix<BigFloat> samples({{1, 0, 3, 1, 0, 0},
                                         {2, 0, 1, 3, 0, 0},
                                         {2, 1, 1, 0, 0, 0},
                                         {1, 3, 4, 0, 0, 0},
                                         {0, 1, 5, 0, 1, 0},
                                         {0, 2, 1, 0, 4, 0},
                                         {0, 0, 0, 0, 0, 2},
                                         {0, 0, 0, 0, 0, 1}});
  const std::vector<int64_t> exponents{0, 1, -1, 0};
  const size_t n = samples.Width();
  Working_Basis_Maker maker(n);
  for(size_t b = mpi::Rank(); b < exponents.size(); b += mpi::Size())
    {
      Dual_Constraint_Group group;
      group.block_index = b;
      group.dim = 1;
      group.num_points = 2;
      group.bilinear_bases[0] = Simple_Matrix<BigFloat>({{1, 1}});
      group.bilinear_bases[1] = Simple_Matrix<BigFloat>({{0, 1}});
      Simple_Matrix<BigFloat> B(2, n - 1);
      for(size_t k = 0; k < 2; ++k)
        {
          group.constraint_constants.push_back(samples(2 * b + k, 0));
          for(size_t j = 1; j < n; ++j)
            B(k, j - 1) = -samples(2 * b + k, j);
        }
      group.constraint_matrix = Constraint_Matrix(B);
      maker.add(group);
    }
  const auto report = maker.make(file.path, exponents, Verbosity::none);
  REQUIRE(report.num_classes == 5);
  if(mpi::Rank() != 0)
    return;
  const auto basis = read_working_basis(file.path);
  REQUIRE(basis.columns.size() == n);

  // Here H = [[1,1],[1,2]], so a pair (x,y) contributes the ordinary
  // dot product of (x,y-x) with the corresponding pair of the other
  // column. Apply T to the samples directly, without forming G.
  Simple_Matrix<BigFloat> transformed(samples.Height(), n);
  for(size_t j = 0; j < n; ++j)
    for(const auto &[i, t] : basis.columns[j])
      for(size_t k = 0; k < samples.Height(); ++k)
        transformed(k, j) += samples(k, i) * t;
  const std::vector<BigFloat> weights{1, 4, BigFloat(1) / 4, 1};
  for(size_t i = 0; i < n; ++i)
    for(size_t j = 0; j <= i; ++j)
      {
        BigFloat dot = 0;
        for(size_t b = 0; b < weights.size(); ++b)
          {
            const auto &x = transformed(2 * b, i);
            const auto &y = transformed(2 * b, j);
            dot += weights[b]
                   * (x * y
                      + (transformed(2 * b + 1, i) - x)
                          * (transformed(2 * b + 1, j) - y));
          }
        CAPTURE(i, j, dot);
        REQUIRE(Abs(dot - BigFloat(i == j)) < BigFloat("1e-90"));
      }
}

TEST_CASE("the file of a working basis")
{
  if(mpi::Rank() != 0)
    return;
  const Temporary_File file;
  const auto basis = example_basis();
  SECTION("read exactly")
  {
    const auto bits = GENERATE(as<long>{}, 128, 256);
    CAPTURE(bits);
    write_working_basis(file.path, basis, bits);
    const auto read = read_working_basis(file.path);
    REQUIRE(read.expected_digits_lost == basis.expected_digits_lost);
    REQUIRE(read.num_entries() == 4);
    REQUIRE(read.columns.size() == basis.columns.size());
    for(size_t j = 0; j < basis.columns.size(); ++j)
      for(size_t k = 0; k < basis.columns[j].size(); ++k)
        {
          CAPTURE(j, k);
          const auto &[i, value] = basis.columns[j][k];
          REQUIRE(read.columns[j].at(k).first == i);
          REQUIRE(log2_abs(BigFloat(read.columns[j][k].second - value))
                  <= log2_abs(value) - static_cast<double>(bits));
        }
    // What was read is written as the same text
    const auto text = [&] {
      std::ifstream is(file.path);
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    const auto written = text();
    write_working_basis(file.path, read, bits);
    REQUIRE(text() == written);
  }
  SECTION("bad files are refused")
  {
    const std::string text
      = GENERATE("", "functional_basis 2\n2 0\n1 1 1 1p0\n0 1 0 1p0\n",
                 "functional_basis 2\n2 0\n0 2 0 1p0 0 1p0\n1 1 1 1p0\n",
                 "functional_basis 2\n1 0\n0 1 0 1p0extra\n",
                 "functional_basis 2\n1 0\n0 1 0 1p0\nextra\n",
                 "functional_basis 1\n1 0\n0 1 0 1p0\n",
                 "functional_basis 2\n2 0\n0 1 0 1p0\n",
                 "functional_basis 2\n1 0\n0 1 0 1\n",
                 "functional_basis 2\n1 0\n0 1 0 xp0\n",
                 "functional_basis 2\n1 0\n1 1 0 1p0\n");
    CAPTURE(text);
    std::ofstream(file.path) << text;
    REQUIRE_THROWS(read_working_basis(file.path));
  }
}

TEST_CASE("only making a working basis needs kernels at its precision")
{
  Pmp2sdp_Parameters parameters;
  parameters.precision = 1024;
  parameters.encoding_points = Encoding_Points_Rule::poleQuadrature;
  const int limit = largest_compiled_precision();
  parameters.working_basis = New_Working_Basis{limit};
  REQUIRE_NOTHROW(parameters.validate());
  REQUIRE(parameters.conversion_precision() == 1792);
  parameters.working_basis = New_Working_Basis{limit + 1};
  REQUIRE_THROWS(parameters.conversion_precision());
  parameters.reuse_sdp = "some/sdp";
  parameters.replace_inputs = {"new.json"};
  REQUIRE_NOTHROW(parameters.validate());
  parameters.use_working_basis_of(parameters.reuse_sdp);
  REQUIRE(parameters.conversion_precision() == 1792);
}

TEST_CASE("the options for a working basis")
{
  const auto parse = [](const std::vector<std::string> &arguments) {
    namespace po = boost::program_options;
    Pmp2sdp_Parameters result;
    const auto options = result.options();
    po::variables_map variables;
    po::store(po::command_line_parser(arguments).options(options).run(),
              variables);
    po::notify(variables);
    return result;
  };
  std::vector<std::string> arguments = std::vector<std::string>{
    "--workingBasisPrecision=300", "--workingBasisFrom", "some/sdp",
    "--workingBasisExtraPrecision=100"};
  CAPTURE(arguments);
  arguments.insert(arguments.end(), {"--precision", "128", "-o", "out"});
  const auto parameters = parse(arguments);
  const auto &basis = std::get<Working_Basis_Of_SDP>(parameters.working_basis);
  REQUIRE(basis.Q_precision == 300);
  REQUIRE(basis.sdp == "some/sdp");
  REQUIRE(parameters.working_basis_extra_precision == 100);
  REQUIRE(parameters.precision == 128);
  arguments.push_back("--workingBasisFrom=other/sdp");
  REQUIRE_THROWS(parse(arguments));
}

namespace
{
Pmp2sdp_Parameters basis_parameters()
{
  Pmp2sdp_Parameters parameters;
  parameters.working_basis = New_Working_Basis{128};
  parameters.precision = 128;
  parameters.working_basis_extra_precision = 128;
  return parameters;
}
}

TEST_CASE("working basis measures each component separately")
{
  Working_Basis basis;
  basis.columns = {{{0, 2}, {2, 3}}, {{1, 5}}, {}};
  Polynomial_Matrix_Program pmp({8, 11, -5}, std::nullopt, 1, {}, {}, {});
  const auto loss = change_basis(pmp, basis, basis_parameters());
  REQUIRE(pmp.objective == std::vector<BigFloat>{1, 55, 0});
  // 16 - 15 = 1. The other component is 55.
  REQUIRE(loss.vectors == Catch::Approx(5 * std::log10(2.0)));
}

TEST_CASE("working basis refuses a zero from nonzero terms")
{
  const Precision_Scope precision(256);
  const auto epsilon = power_of_2(-240);
  // (1 + e)^2 - (1 + 2 e) = e^2, which rounds away in the
  // product. A genuine cancellation gives the same stored sum.
  Working_Basis basis;
  basis.columns = {{{0, 1 + epsilon}, {1, -1}}, {{0, 1}}};
  const bool exact_zero = GENERATE(false, true);
  const BigFloat x = exact_zero ? BigFloat(1) : 1 + epsilon;
  Polynomial_Matrix_Program pmp({x, x + epsilon}, std::nullopt, 1, {}, {}, {});
  REQUIRE_THROWS(change_basis(pmp, basis, basis_parameters()));
}

// Applying the basis also works beyond the compiled kernel widths.
// The powers of two cancel between factors, even 8000 bits apart.
TEST_CASE("working basis with unequal scales across the kernel limit")
{
  const Thread_Limit limit(1);
  const auto apply = [](const int bits) {
    const Precision_Scope precision(bits);
    constexpr size_t n = 131;
    const auto large = power_of_2(4000), small = power_of_2(-4000);
    Polynomial_Vector input(n);
    input[0].coefficients = {large, -large};
    input[1].coefficients = {small, small / 3};
    Simple_Matrix<Polynomial_Vector> block(1, 1);
    block(0, 0) = input;
    std::vector<Polynomial_Vector_Matrix> matrices;
    matrices.emplace_back(block, std::nullopt, std::nullopt, std::nullopt,
                          std::vector<BigFloat>{2, 4}, std::nullopt,
                          std::nullopt, std::nullopt);
    std::vector<BigFloat> objective(n, 0);
    objective[0] = 1;
    Polynomial_Matrix_Program pmp(objective, std::nullopt, 1,
                                  std::move(matrices), {0}, {"block"});
    Working_Basis basis;
    basis.columns.resize(n);
    for(size_t j = 0; j < n - 1; ++j)
      {
        basis.columns[j]
          = {{0, small / 2}, {0, small / 2}, {1, large / (j + 1)}};
        if(j > 1)
          basis.columns[j].emplace_back(j, 1);
      }
    basis.columns.back() = {{n - 1, 1}};
    const auto loss = change_basis(pmp, basis, basis_parameters());
    return std::pair(pmp.matrices.front().sampled_values.value()(0, 0),
                     loss.blocks.front());
  };
  const int bits = largest_compiled_precision();
  const auto [reference, expected_loss] = apply(bits + 64);
  const auto [result, actual_loss] = apply(bits);
  REQUIRE(result.back().empty());
  REQUIRE(actual_loss == Catch::Approx(expected_loss).margin(1e-12));
  for(size_t j = 0; j < reference.size(); ++j)
    {
      CAPTURE(j);
      const auto &a = result[j];
      const auto &b = reference[j];
      REQUIRE(a.size() == b.size());
      for(size_t k = 0; k < a.size(); ++k)
        REQUIRE(log2_abs(a[k] - b[k]) < 32 - bits);
    }
}

// The reference sums are small exact integers.
TEST_CASE("change_basis")
{
  const size_t dim = 3, size = 4;
  // In the original basis, for the pair (r, s): the component i has the degree
  // i, and is zero for i = r + s
  const auto old_coefficient
    = [](const size_t r, const size_t s, const size_t i, const size_t degree) {
        return i == r + s ? 0 : int(1 + r * s + 5 * (r + s) + 7 * i * degree);
      };
  Simple_Matrix<Polynomial_Vector> polynomials(dim, dim);
  for(size_t r = 0; r < dim; ++r)
    for(size_t s = 0; s < dim; ++s)
      for(size_t i = 0; i < size; ++i)
        {
          Polynomial p(i + 1, BigFloat(0));
          for(size_t degree = 0; degree <= i; ++degree)
            p.coefficients[degree] = old_coefficient(r, s, i, degree);
          polynomials(r, s).push_back(p);
        }
  std::vector<Polynomial_Vector_Matrix> matrices;
  matrices.emplace_back(polynomials, std::nullopt, std::nullopt, std::nullopt,
                        std::vector<BigFloat>{1, 2, 3, 4}, std::nullopt,
                        std::nullopt, std::nullopt);
  // This rank has the second of two blocks
  Polynomial_Matrix_Program pmp({1, 2, 3, 4}, std::nullopt, 2,
                                std::move(matrices), {1}, {"block"});

  const int T[size][size]
    = {{1, 0, -2, 3}, {0, 5, 0, 1}, {0, -7, 1, 0}, {0, 0, 4, -1}};
  Working_Basis basis;
  basis.columns.resize(size);
  for(size_t j = 0; j < size; ++j)
    for(size_t i = 0; i < size; ++i)
      if(T[i][j] != 0)
        basis.columns[j].emplace_back(i, BigFloat(T[i][j]));

  const int num_threads = GENERATE(1, 3);
  CAPTURE(num_threads);
  const Thread_Limit thread_limit(num_threads);
  const auto digits_lost = change_basis(pmp, basis, basis_parameters());

  for(size_t r = 0; r < dim; ++r)
    for(size_t s = 0; s < dim; ++s)
      for(size_t j = 0; j < size; ++j)
        for(size_t k = 0; k < size; ++k)
          {
            CAPTURE(r, s, j, k);
            int expected = 0;
            for(size_t i = 0; i < size; ++i)
              {
                int power = 1;
                for(size_t d = 0; d <= i; ++d)
                  {
                    expected += T[i][j] * old_coefficient(r, s, i, d) * power;
                    power *= int(k + 1);
                  }
              }
            const auto &values
              = pmp.matrices.at(0).sampled_values.value()(r, s).at(j);
            REQUIRE((values.empty() ? BigFloat(0) : values.at(k)) == expected);
          }
  REQUIRE(pmp.objective == std::vector<BigFloat>{1, -11, 17, 1});
  REQUIRE(pmp.normalization.value() == std::vector<BigFloat>{1, 0, -2, 3});
  REQUIRE(digits_lost.blocks.size() == 2);
  REQUIRE(digits_lost.blocks[0] == 0);
}
}

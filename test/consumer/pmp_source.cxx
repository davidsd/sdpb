// Uses the installed SDPB library: a program with an input format of its own,
// read through a PMP_Source and converted by pmp2sdp().
//   pmp_source --work <dir> [--reference <dir>] <pmp2sdp options>
// with pmp2sdp's options --output, --precision, ... (Pmp2sdp_Parameters).
// Writes in the work directory objective.json (the objective and normalization
// of test/data/end-to-end_tests/1d/input/pmp.json), block.gen (a file of this
// program's made-up format: the block is made in memory) and input.nsv, which
// lists both. pmp2sdp() reads input.nsv with a factory for .gen files.
// The .gen source makes pmp.json's block with all ranks of its group: each
// parses some of the coefficients (pmp.json's strings) and sends them to the
// block's owner.
// With a reference (the output of pmp2sdp -i pmp.json -p 128 -f json on one
// process), the SDP must be the same, except control.json and pmp_info.json.
// On 3 or more processes, the .gen source must have a group of 2 or more.

#include <sdpb/pmp2sdp/Pmp2sdp_Parameters.hxx>
#include <sdpb/pmp2sdp/pmp2sdp.hxx>
#include <sdpb/pmp_read/PMP_Source.hxx>
#include <sdpb/sdpb_util/Damped_Rational.hxx>
#include <sdpb/sdpb_util/Environment.hxx>
#include <sdpb/sdpb_util/Timers/Timers.hxx>

#include <El.hpp>

#include "compare_sdp.hxx"

#include <boost/program_options.hpp>

#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace
{
namespace fs = std::filesystem;
namespace po = boost::program_options;

// pmp.json's polynomials 1 + x^4 and x^2 + x^4/12: coefficients of 1, x, ...
const std::vector<std::string> coefficient_strings{
  "1",
  "0",
  "0",
  "0",
  "1",
  "0",
  "0",
  "1",
  "0",
  "0.08333333333333333333333333333333333333333333333333333333333333"
  "3333333333333333333333333333333333333333333333333333333333333333"
  "3333333333333333333333333333333333333333333333333333333333333333"
  "3333333333333333333333333333333333333333333"};
// pmp.json's prefactor e^-x
const char *exp_minus_one
  = "0.36787944117144232159552377016146086744581113103176783450783680"
    "1697461495744899803357147274345919643746627325276843995208246975"
    "7927901290086266535894940987830921943673773381150486389911251456"
    "1634498772";

Sdpb::Polynomial
polynomial(const std::vector<El::BigFloat> &coefficients, const size_t begin)
{
  Sdpb::Polynomial p;
  p.coefficients.assign(coefficients.begin() + begin,
                        coefficients.begin() + begin + 5);
  return p;
}

// A .gen file: one block, made in memory by all ranks of the group
class Generated_Source final : public Sdpb::PMP_Source
{
public:
  explicit Generated_Source(fs::path path) : path(std::move(path)) {}

  [[nodiscard]] std::string name() const override { return path.string(); }

  // Much more than objective.json's size in bytes: on three or more ranks,
  // its group has several
  [[nodiscard]] size_t cost() const override { return 1000000; }

  Sdpb::PMP_Read_Result read(const Sdpb::PMP_Read_Context &context) override
  {
    const auto &group = context.group;
    group_size = group.Size();
    // Coefficient k is parsed on rank k % group_size of the group. The
    // block's owner gets the sum over the ranks, which is exact: the other
    // ranks have zeros.
    std::vector<El::BigFloat> coefficients(coefficient_strings.size(),
                                           El::BigFloat(0));
    for(size_t k = group.Rank(); k < coefficients.size(); k += group_size)
      coefficients.at(k) = El::BigFloat(coefficient_strings.at(k));
    const int root = context.owner(0);
    El::mpi::Reduce(coefficients.data(), coefficients.size(), El::mpi::SUM,
                    root, group);

    Sdpb::PMP_Read_Result result;
    result.num_matrices = 1;
    if(context.owns(0))
      {
        const Sdpb::Polynomial_Vector vector{polynomial(coefficients, 0),
                                             polynomial(coefficients, 5)};
        const Sdpb::Damped_Rational prefactor{
          1, Sdpb::Boost_Float(exp_minus_one), {}};
        result.parsed_matrices.emplace(
          0, Sdpb::Polynomial_Vector_Matrix(
               Sdpb::Simple_Matrix<Sdpb::Polynomial_Vector>({{vector}}),
               prefactor, std::nullopt, context.max_num_poles, std::nullopt,
               std::nullopt, std::nullopt, std::nullopt));
      }
    return result;
  }

  int group_size = 0;

private:
  fs::path path;
};

void write_inputs(const fs::path &work)
{
  fs::create_directories(work);
  std::ofstream(work / "objective.json")
    << R"({"objective": ["0", "-1"], "normalization": ["1", "0"]})"
    << "\n";
  std::ofstream(work / "block.gen") << "made in memory\n";
  std::ofstream nsv(work / "input.nsv", std::ios::binary);
  nsv << "objective.json" << '\0' << "block.gen" << '\0';
}

int run(int argc, char **argv, const Sdpb::Environment &env)
{
  Sdpb::Pmp2sdp_Parameters parameters;
  fs::path work, reference;
  po::options_description description("pmp_source options");
  description.add_options()("work", po::value<fs::path>(&work)->required(),
                            "Directory for the input files");
  description.add_options()("reference", po::value<fs::path>(&reference),
                            "SDP that pmp2sdp wrote from pmp.json");
  description.add(parameters.options());
  po::variables_map variables;
  po::store(po::parse_command_line(argc, argv, description), variables);
  po::notify(variables);
  parameters.command_arguments.assign(argv, argv + argc);

  Sdpb::Environment::set_precision(parameters.precision);

  if(El::mpi::Rank() == 0)
    write_inputs(work);
  El::mpi::Barrier();

  Generated_Source *generated = nullptr;
  const auto sources = Sdpb::pmp_sources_from_files(
    {work / "input.nsv"},
    [&generated](const fs::path &path) -> std::unique_ptr<Sdpb::PMP_Source> {
      if(path.extension() != ".gen")
        return nullptr;
      auto source = std::make_unique<Generated_Source>(path);
      generated = source.get();
      return source;
    });
  if(sources.size() != 2 || generated == nullptr)
    {
      std::cerr << "pmp_source: expected objective.json and block.gen in "
                << (work / "input.nsv") << "\n";
      return 1;
    }

  Sdpb::Timers timers(env, parameters.verbosity);
  const size_t num_blocks = Sdpb::pmp2sdp(env, sources, parameters, timers);

  int failed = 0;
  const int max_group_size = El::mpi::AllReduce(
    generated->group_size, El::mpi::MAX, El::mpi::COMM_WORLD);
  if(El::mpi::Size() >= 3 && max_group_size < 2)
    {
      if(El::mpi::Rank() == 0)
        std::cerr << "pmp_source: block.gen was read by one rank only, on "
                  << El::mpi::Size() << " ranks\n";
      failed = 1;
    }
  if(!reference.empty() && El::mpi::Rank() == 0
     && consumer_test::compare("pmp_source", parameters.output_path, reference)
          != 0)
    failed = 1;
  failed = El::mpi::AllReduce(failed, El::mpi::MAX, El::mpi::COMM_WORLD);
  if(failed == 0 && El::mpi::Rank() == 0)
    std::cout << "pmp_source: wrote " << num_blocks << " blocks to "
              << parameters.output_path << " on " << El::mpi::Size()
              << " ranks (group of block.gen: " << max_group_size << ")"
              << (reference.empty() ? "" : ", the same as the reference")
              << "\n";
  return failed;
}
}

int main(int argc, char **argv)
{
  Sdpb::Environment env(argc, argv);
  try
    {
      return run(argc, argv, env);
    }
  catch(const std::exception &e)
    {
      std::cerr << "pmp_source: " << e.what() << "\n" << std::flush;
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  return 1;
}

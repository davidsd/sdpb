#include "Approx_Parameters.hxx"

#include "sdpb/sdp_solve/Solver_Parameters/Memory_Limit.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/program_options.hpp>
#include <fstream>

namespace Sdpb
{
namespace fs = std::filesystem;
namespace po = boost::program_options;

Approx_Parameters::Approx_Parameters(int argc, char *argv[],
                                     const Environment &env,
                                     std::ostream &help_output)
    : memory_limit_translator(env.initial_node_mem_available())
{
  po::options_description required_options("Required options");
  required_options.add_options()(
    "sdp", po::value<fs::path>(&sdp_path)->required(),
    "File or directory containing preprocessed SDP input corresponding to the "
    "solution.");
  required_options.add_options()(
    "precision", boost::program_options::value<size_t>(&precision)->required(),
    "Use the same precision in bits as the sdpb solve.");
  required_options.add_options()(
    "newSdp", po::value<fs::path>(&new_sdp_path)->required(),
    "A nearby SDP or a null-separated list (.nsv) of nearby SDPs sharing the "
    "bilinear bases.");

  po::options_description cmd_line_options;
  cmd_line_options.add(required_options);

  po::options_description basic_options("Basic options");
  basic_options.add_options()("help,h", "Show this helpful message.");
  basic_options.add_options()(
    "paramFile,p", po::value<fs::path>(&param_path),
    "Any parameter can optionally be set via this file in key=value "
    "format. Command line arguments override values in the parameter "
    "file.");
  basic_options.add_options()(
    "maxMemory",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &s) {
        this->max_memory = memory_limit_translator.from_string(s);
      })
      ->default_value("70%"),
    "Memory to keep on each node for reuse, as for sdpb (e.g. 8G or 70%).");
  basic_options.add_options()(
    "solutionDir", po::value<fs::path>(&solution_dir),
    "The outDir of a primal-dual optimum from sdpb --writeSolution=x,y,X,Y "
    "(x,y suffice for --linear). Defaults to sdp with '_out' appended.");
  basic_options.add_options()(
    "linear", po::bool_switch(&linear_only)->default_value(false),
    "Compute only the linear term. This skips the Schur factorization.");
  basic_options.add_options()(
    "verbosity",
    po::value<Verbosity>(&verbosity)->default_value(Verbosity::regular),
    "Verbosity.  0 -> no output, 1 -> regular output, 2 -> debug output, 3 -> "
    "trace output");

  cmd_line_options.add(basic_options);

  po::variables_map variables_map;
  po::store(po::parse_command_line(argc, argv, cmd_line_options),
            variables_map);
  if(variables_map.count("help"))
    {
      if(mpi::Rank() == 0)
        help_output << cmd_line_options << std::endl;
      return;
    }
  if(variables_map.count("paramFile"))
    {
      const auto path = variables_map["paramFile"].as<fs::path>();
      std::ifstream ifs(path);
      SDPB_ASSERT(ifs.good(), "Could not open ", path);
      po::store(po::parse_config_file(ifs, cmd_line_options), variables_map);
    }
  po::notify(variables_map);
  SDPB_ASSERT(fs::exists(sdp_path), "SDP path does not exist: ", sdp_path);
  SDPB_ASSERT(fs::exists(new_sdp_path),
              "New SDP path does not exist: ", new_sdp_path);
  if(!variables_map.count("solutionDir"))
    {
      solution_dir = sdp_path;
      if(solution_dir.filename().empty() || solution_dir.filename() == ".")
        solution_dir = solution_dir.parent_path();
      solution_dir += "_out";
    }
}

std::ostream &operator<<(std::ostream &os, const Approx_Parameters &p)
{
  os << std::boolalpha << "sdp                          = " << p.sdp_path
     << '\n'
     << "newSdp                       = " << p.new_sdp_path << '\n'
     << "maxMemory                    = " << p.max_memory << '\n'
     << "precision(actual)            = " << p.precision << "("
     << mpf_get_default_prec() << ")" << '\n'
     << "solutionDir                  = " << p.solution_dir << '\n'
     << "linear                       = " << p.linear_only << '\n'
     << "verbosity                    = " << p.verbosity << '\n'
     << '\n';
  return os;
}
}

#include "Approx_Parameters.hxx"

#include "sdpb/sdp_solve/Solver_Parameters/Memory_Limit.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/program_options.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;
namespace po = boost::program_options;

Approx_Parameters::Approx_Parameters(int argc, char *argv[],
                                     const Environment &env)
    : memory_limit_translator(env.initial_node_mem_available())
{
  std::string write_solution_string;
  using namespace std::string_literals;

  po::options_description required_options("Required options");
  required_options.add_options()(
    "sdp", po::value<fs::path>(&sdp_path)->required(),
    "File or directory containing preprocessed SDP input corresponding to the "
    "solution.");
  required_options.add_options()(
    "precision", boost::program_options::value<size_t>(&precision)->required(),
    "The precision, in the number of bits, for numbers in the "
    "computation. "
    " This should be less than or equal to the precision used when "
    "generating the solution with 'sdpb'.  GMP will round "
    "this up to a multiple of 32 or 64, depending on the system.");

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
    "newSdp", po::value<fs::path>(&new_sdp_path),
    "A file containing either preprocessed input for the SDP you wish to "
    "approximate, or a null separated list of files with preprocessed input.");
  basic_options.add_options()(
    "maxMemory",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &s) {
        this->max_memory = memory_limit_translator.from_string(s);
      })
      ->default_value("80%"),
    "Maximum amount of memory that can be used for SDPB allocations "
    "on each node, in bytes."
    " Optional suffixes: B (bytes), K/KB/KiB (kilobytes), M/MB/MiB "
    "(megabytes), "
    "G/GB/GiB (gigabytes), % (percents of the memory available at program "
    "start: MemAvailable, or what the job's memory limit leaves if that is "
    "less)");
  basic_options.add_options()(
    "maxSharedMemory",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &s) {
        this->max_shared_memory = memory_limit_translator.from_string(s);
      })
      ->default_value("0"),
    "Maximum amount of memory that can be used for MPI shared windows "
    "on each node, in bytes. 0 means no separate limit."
    " Optional suffixes: B (bytes), K/KB/KiB (kilobytes), M/MB/MiB "
    "(megabytes), "
    "G/GB/GiB (gigabytes), % (percents of the memory available at program "
    "start: MemAvailable, or what the job's memory limit leaves if that is "
    "less)");
  basic_options.add_options()(
    "solutionDir", boost::program_options::value<fs::path>(&solution_dir),
    "The directory with the text format solutions of x and y for the primary "
    "sdp. It must also contain either X and Y or the solver state. "
    "Defaults to sdp with '_out' appended.");
  basic_options.add_options()(
    "writeSolverState",
    po::bool_switch(&write_solver_state)->default_value(false),
    "Write the solver state in solutionDir.  This allows later invocations of "
    "approx_objective to skip the time consuming part of setting up the "
    "solver.");
  basic_options.add_options()(
    "linear", po::bool_switch(&linear_only)->default_value(false),
    "Only compute the linear correction, not the quadratic correction.  "
    "This avoids having to compute an expensive inverse.");
  basic_options.add_options()(
    "procGranularity", po::value<size_t>(&proc_granularity)->default_value(1),
    "procGranularity must evenly divide number of processes per node.\n\n"
    "The minimum number of cores in a group, used during load balancing.\n"
    "Pros of setting procGranularity > 1:\n"
    "- --procGranularity=2 or --procGranularity=4 "
    "prevents group size from being a prime number (e.g. 11 or 13).\n"
    "  Prime numbers lead to 1D grids (e.g. 11x1 or 13x1), "
    "which could be bad for performance and memory (e.g. in El::Trsm()).\n"
    "  This can be important for large blocks.\n"
    "Cons: \n"
    "- Load balancing may become worse.\n"
    "- Small blocks are assigned to larger groups, "
    "which introduces extra performance overhead.");
  basic_options.add_options()(
    "verbosity",
    po::value<Verbosity>(&verbosity)->default_value(Verbosity::regular),
    "Verbosity.  0 -> no output, 1 -> regular output, 2 -> debug output, 3 -> "
    "trace output");

  cmd_line_options.add(basic_options);

  po::options_description obsolete_options("Obsolete options");
  obsolete_options.add_options()(
    "procsPerNode", po::value<size_t>(),
    "[OBSOLETE] The number of MPI processes running on a node. "
    "Determined automatically from MPI environment.");
  cmd_line_options.add(obsolete_options);

  po::variables_map variables_map;
  try
    {
      po::store(po::parse_command_line(argc, argv, cmd_line_options),
                variables_map);

      if(variables_map.count("help") != 0)
        {
          if(El::mpi::Rank() == 0)
            {
              std::cout << cmd_line_options << '\n';
            }
        }
      else
        {
          if(variables_map.count("paramFile") != 0)
            {
              param_path = variables_map["paramFile"].as<fs::path>();
              std::ifstream ifs(param_path);
              SDPB_ASSERT(ifs.good(), "Could not open ", param_path);
              po::store(po::parse_config_file(ifs, cmd_line_options),
                        variables_map);
            }

          po::notify(variables_map);

          SDPB_ASSERT(fs::exists(sdp_path), "SDP path does not exist: ", sdp_path);
          SDPB_ASSERT(new_sdp_path.empty() || fs::exists(new_sdp_path),
                 "New SDP path does not exist: ", sdp_path);

          if(variables_map.count("solutionDir") == 0)
            {
              solution_dir = sdp_path;
              if(solution_dir.filename() == ".")
                {
                  solution_dir = solution_dir.parent_path();
                }
              solution_dir += "_out";
            }

          if(El::mpi::Rank() == 0)
            {
              if(variables_map.count("procsPerNode") != 0)
                {
                  SDPB_PRINT_WARNING(
                    "--procsPerNode option is obsolete. The number of "
                    "MPI processes running on a node is determined "
                    "automatically from MPI environment.");
                }
            }
        }
    }
  catch(po::error &e)
    {
      El::ReportException(e);
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
}

std::ostream &operator<<(std::ostream &os, const Approx_Parameters &p)
{
  os << std::boolalpha << "sdp                          = " << p.sdp_path
     << '\n'
     << "newSdp                       = " << p.new_sdp_path << '\n'
     << "procsGranularity             = " << p.proc_granularity << '\n'
     << "maxSharedMemory              = " << p.max_shared_memory << '\n'
     << "precision(actual)            = " << p.precision << "("
     << mpf_get_default_prec() << ")" << '\n'
     << "solutionDir                  = " << p.solution_dir << '\n'
     << "writeSolverState             = " << p.write_solver_state << '\n'
     << "verbosity                    = " << p.verbosity << '\n'
     << '\n';
  return os;
}
}

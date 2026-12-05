#include "SDPB_Parameters.hxx"
#include "sdpb_version.hxx"

#include <boost/program_options.hpp>
#include <cmath>
#include <string>
#include <El.hpp>
#include <archive.h>
#include <cblas.h>
#include <mpfr.h>
#include <libxml/xmlversion.h>
#include <rapidjson/rapidjson.h>
#include <mps/mps.h>

namespace fs = std::filesystem;

namespace po = boost::program_options;

SDPB_Parameters::SDPB_Parameters(int argc, char *argv[],
                                 const Environment &env)
    : SDPB_Parameters({std::vector<std::string>(argv + 1, argv + argc)}, false,
                      env)
{}

SDPB_Parameters::SDPB_Parameters(
  const std::vector<std::vector<std::string>> &arg_lists,
  const bool throw_on_error, const Environment &env)
    : solver(env)
{
  std::string write_solution_string;
  using namespace std::string_literals;

  po::options_description required_options("Required options");
  required_options.add_options()(
    "sdpDir,s", po::value<fs::path>(&sdp_path)->required(),
    "SDP to solve: directory or zip file created by pmp2sdp, "
    "or a file in SDPA format (.dat, .dat-s, .dat.gz, .dat-s.gz).");

  po::options_description cmd_line_options;
  cmd_line_options.add(required_options);

  po::options_description basic_options("Basic options");
  basic_options.add_options()("help,h", "Show this helpful message.");
  basic_options.add_options()("version",
                              "Show version and configuration info.");
  basic_options.add_options()(
    "paramFile,p", po::value<fs::path>(&param_path),
    "Any parameter can optionally be set via this file in key=value "
    "format. Command line arguments override values in the parameter "
    "file.");
  basic_options.add_options()(
    "outDir,o", po::value<fs::path>(&out_directory),
    "The optimal solution is saved to this directory in Mathematica "
    "format. Defaults to sdpDir with '_out' appended.");
  basic_options.add_options()(
    "noFinalCheckpoint",
    po::bool_switch(&no_final_checkpoint)->default_value(false),
    "Don't save a final checkpoint after terminating (useful when "
    "debugging).");
  basic_options.add_options()(
    "reconstructXYmu",
    po::value<std::string>(&reconstruct_XY_mu)
      ->default_value("")
      ->notifier([](const std::string &s) {
        if(s.empty())
          return;
        // As El::BigFloat reads it later (any exponent; no inf or nan)
        mpf_t value;
        mpf_init(value);
        const bool valid
          = mpf_set_str(value, s.c_str(), 10) == 0 && mpf_sgn(value) > 0;
        mpf_clear(value);
        if(!valid)
          throw po::invalid_option_value("--reconstructXYmu=" + s
                                         + " (expected a positive number)");
      }),
    "Start from a text checkpoint (--initialCheckpointDir) that has only "
    "x_*.txt and y.txt: set X = sum_p A_p x_p (exact) and Y = mu X^{-1} "
    "(exact on the central path) with the given mu. Meant for runs whose "
    "binary checkpoint is lost but whose final x, y and mu are known; follow "
    "it with a few centering iterations (centering parameters 1) to restore "
    "exact dual feasibility. Polynomial matrix programs only.");
  basic_options.add_options()(
    "writeSolution",
    po::value<std::string>(&write_solution_string)->default_value("x,y"s),
    "A comma separated list of vectors and matrices to write into the output "
    "directory.  The default only writes the vectors 'x' and 'y' "
    "(only 'x' for SDPA problems). "
    "If you add 'z', SDPB will also write the vector z "
    "restored from y with the help of sdp/normalization.json. "
    "If you add the 'X' and 'Y' matrices, then the output directory can be "
    "used as a final text checkpoint. "
    "Runs started from text checkpoints will very close to, but "
    "not bitwise identical to, the original run.\nTo only output the result "
    "(because, for example, you only want to know if SDPB found a primal "
    "feasible point), set this to an empty string.\nFor SDPA problems, "
    "only 'x', 'X' and 'Y' are available.");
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
  basic_options.add_options()(
    "controlDir", po::value<fs::path>(&control_dir),
    "Resident mode: load the SDP once, then read commands (solve, update "
    "blocks, set coefficients, save iterates, ...) from files in this "
    "directory and answer each in a result file, until 'quit'. "
    "See src/sdpb/resident/Readme.md. Without it, SDPB solves once.");
  basic_options.add_options()(
    "controlIdleTimeout",
    po::value<int64_t>(&control_idle_timeout)->default_value(0),
    "Resident mode: exit after this many seconds without a command "
    "(0: wait forever).");

  po::options_description obsolete_options("Obsolete options");
  obsolete_options.add_options()(
    "procsPerNode", po::value<size_t>(),
    "[OBSOLETE] The number of MPI processes running on a node. "
    "Determined automatically from MPI environment.");

  cmd_line_options.add(basic_options);
  cmd_line_options.add(obsolete_options);
  cmd_line_options.add(solver.options());
  // options that are now the behaviour, parsed but not in --help
  po::options_description parse_options;
  parse_options.add(cmd_line_options);
  parse_options.add(Solver_Parameters::retired_options());

  po::variables_map variables_map;
  try
    {
      for(const auto &args : arg_lists)
        po::store(po::command_line_parser(args)
                    .options(parse_options)
                    .run(),
                  variables_map);

      if(variables_map.count("help") != 0)
        {
          if(El::mpi::Rank() == 0)
            {
              std::cout << "SDPB v" << SDPB_VERSION_STRING << "\n";
              std::cout << cmd_line_options << '\n';
            }
        }
      else if(variables_map.count("version") != 0)
        {
          if(El::mpi::Rank() == 0)
            {
              El::Output("SDPB ", SDPB_VERSION_STRING);
              El::Output("\nDependencies: ");
              El::Output("  Boost ", BOOST_LIB_VERSION);
              El::Output("  Elemental ", EL_VERSION_MAJOR, ".",
                         EL_VERSION_MINOR);
              El::Output("  FLINT ", FLINT_VERSION);
              El::Output("  GMP ", gmp_version);
#if defined ARCHIVE_VERSION_STRING
              El::Output("  ", ARCHIVE_VERSION_STRING);
#elif defined ARCHIVE_LIBRARY_VERSION
              // this macro is defined in older versions, e.g. libarchive 2.0
              El::Output("  ", ARCHIVE_LIBRARY_VERSION);
#elif defined ARCHIVE_VERSION_ONLY_STRING
              El::Output("  libarchive ", ARCHIVE_VERSION_ONLY_STRING);
#else
              El::Output("  libarchive");
#endif
              El::Output("  libxml ", LIBXML_DOTTED_VERSION);
              El::Output("  MPFR ", MPFR_VERSION_STRING);
              // TODO: linker fails with "undefined reference ot mps_get_version()"
              // even though we link to MPSolve library.
              // Thus, we have to use MPS_MAJOR_VERSION etc.
              // El::Output("  MPSolve ", mps_get_version());
              El::Output("  MPSolve ", MPS_MAJOR_VERSION, ".",
                         MPS_MINOR_VERSION, ".", MPS_PATCH_VERSION);
              El::Output("  RapidJSON ", RAPIDJSON_VERSION_STRING);
              // We should also print CBLAS version,
              // but the standard interface cblas.h does not have version macro.
              // Thus, we can print it only for specific implementations.

              // detect OpenBLAS using any OpenBLAS-specific macro from cblas.h
#ifdef OPENBLAS_THREAD
              // e.g.: OpenBLAS 0.3.20 NO_LAPACKE DYNAMIC_ARCH NO_AFFINITY SkylakeX MAX_THREADS=64
              El::Output("  ", openblas_get_config());
#else
              // TODO print info for other CBLAS implementations
              // (FlexiBLAS, BLIS, Intel MKL...)
              El::Output("  CBLAS");
#endif

              El::Output();
              El::PrintVersion();
              El::PrintConfig();
              El::PrintCCompilerInfo();
              El::PrintCxxCompilerInfo();
            }
        }
      else
        {
          if(variables_map.count("paramFile") != 0)
            {
              param_path = variables_map["paramFile"].as<fs::path>();
              std::ifstream ifs(param_path);
              ASSERT(ifs.good(), "Could not open '", param_path);

              po::store(po::parse_config_file(ifs, parse_options),
                        variables_map);
            }

          po::notify(variables_map);
          Solver_Parameters::check_retired_options(variables_map);
          solver.apply_behaviour(is_sdpa(), !variables_map["errorFloorFactor"].defaulted());

          ASSERT(fs::exists(sdp_path),
                 "sdp directory does not exist:", sdp_path);

          if(variables_map.count("outDir") == 0)
            {
              out_directory = sdp_path;
              if(out_directory.filename() == ".")
                {
                  out_directory = out_directory.parent_path();
                }
              out_directory += "_out";
            }

          if(variables_map.count("checkpointDir") == 0)
            {
              solver.checkpoint_out = sdp_path;
              if(solver.checkpoint_out.filename() == ".")
                {
                  solver.checkpoint_out = solver.checkpoint_out.parent_path();
                }
              solver.checkpoint_out += ".ck";
            }

          if(variables_map.count("initialCheckpointDir") == 0)
            {
              solver.checkpoint_in = solver.checkpoint_out;
            }
          else
            {
              require_initial_checkpoint = true;
            }

          if(is_sdpa() && variables_map["writeSolution"].defaulted())
            write_solution_string = "x";
          write_solution = Write_Solution(write_solution_string);
          if(is_sdpa() && (write_solution.vector_y || write_solution.vector_z))
            {
              if(El::mpi::Rank() == 0)
                PRINT_WARNING("--writeSolution: 'y' and 'z' are not "
                              "available for SDPA problems and will be "
                              "ignored.");
              write_solution.vector_y = false;
              write_solution.vector_z = false;
            }

          if(El::mpi::Rank() == 0)
            {
              fs::create_directories(out_directory);
              std::ofstream ofs(out_directory / "out.txt");
              ASSERT(ofs.good(), "Cannot write to outDir: ", out_directory);
            }

          if(El::mpi::Rank() == 0 && verbosity >= Verbosity::regular)
            {
              if(variables_map.count("procsPerNode") != 0)
                {
                  PRINT_WARNING(
                    "--procsPerNode option is obsolete. The number of "
                    "MPI processes running on a node is determined "
                    "automatically from MPI environment.");
                }
            }
        }
    }
  catch(po::error &e)
    {
      if(throw_on_error)
        throw std::runtime_error(e.what());
      El::ReportException(e);
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
}

bool SDPB_Parameters::is_sdpa() const
{
  auto path = sdp_path;
  if(path.extension() == ".gz")
    path.replace_extension();
  return path.extension() == ".dat" || path.extension() == ".dat-s";
}

boost::property_tree::ptree to_property_tree(const SDPB_Parameters &p)
{
  boost::property_tree::ptree result(to_property_tree(p.solver));

  result.put("sdpDir", p.sdp_path.string());
  result.put("outDir", p.out_directory.string());
  result.put("noFinalCheckpoint", p.no_final_checkpoint);
  if(!p.reconstruct_XY_mu.empty())
    result.put("reconstructXYmu", p.reconstruct_XY_mu);
  result.put("writeSolution", p.write_solution);
  result.put("procGranularity", p.proc_granularity);
  result.put("verbosity", static_cast<int>(p.verbosity));

  return result;
}

std::ostream &operator<<(std::ostream &os, const SDPB_Parameters &p)
{
  os << "SDP directory   : " << p.sdp_path << '\n'
     << "out directory   : " << p.out_directory << '\n'
     << "\nParameters:\n"
     << p.solver << "noFinalCheckpoint            = " << p.no_final_checkpoint
     << '\n'
     << "writeSolution                = " << p.write_solution << '\n'
     << "procGranularity              = " << p.proc_granularity << '\n'
     << "verbosity                    = " << static_cast<int>(p.verbosity)
     << '\n';
  return os;
}

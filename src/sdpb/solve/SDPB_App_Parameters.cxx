#include "SDPB_App_Parameters.hxx"
#include "save_solution.hxx"

#include "sdpb/sdpb_util/ReportException.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_version.hxx"

#include <boost/config.hpp>
#include <boost/io/ios_state.hpp>
#include <boost/program_options.hpp>
#include <archive.h>
#include <cblas.h>
#include <flint/flint.h>
#include <mpfr.h>
#include <libxml/xmlversion.h>
#include <rapidjson/rapidjson.h>
#include <mps/version.h>
#include <oneapi/tbb/version.h>

#include <fstream>
#include <iostream>
#include <string>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace po = boost::program_options;

SDPB_App_Parameters::SDPB_App_Parameters(int argc, char **argv,
                                         const SDP_Program &program,
                                         const Environment &env)
    : parameters(env)
{
  parameters.command_arguments.assign(argv, argv + argc);
  fs::path param_path;

  po::options_description required_options("Required options");
  required_options.add_options()(
    "sdpDir,s", po::value<fs::path>(&sdp_path)->required(),
    program.accepts_sdpa
      ? "SDP to solve: directory or zip file created by pmp2sdp, "
        "or a file in SDPA format (.dat, .dat-s, .dat.gz, .dat-s.gz)."
      : "SDP to solve: directory or zip file created by pmp2sdp.");

  po::options_description cmd_line_options;
  cmd_line_options.add(required_options);
  if(!program.options.options().empty())
    cmd_line_options.add(program.options);

  po::options_description basic_options("Basic options");
  basic_options.add_options()("help,h", "Show this helpful message.");
  basic_options.add_options()("version",
                              "Show version and configuration info.");
  basic_options.add_options()(
    "paramFile,p", po::value<fs::path>(&param_path),
    "Any parameter can optionally be set via this file in key=value "
    "format. Command line arguments override values in the parameter "
    "file.");
  // The library's options in the same list, so that --help shows one list
  const auto sdpb_options = parameters.options();
  for(const auto &option : sdpb_options.options())
    basic_options.add(option);

  po::options_description obsolete_options("Obsolete options");
  obsolete_options.add_options()(
    "procsPerNode", po::value<size_t>(),
    "[OBSOLETE] The number of MPI processes running on a node. "
    "Determined automatically from MPI environment.");
  obsolete_options.add_options()(
    "procGranularity", po::value<size_t>(),
    "[OBSOLETE] The minimum number of processes that share a block. "
    "Now each block belongs to one process, whose threads share it.");
  obsolete_options.add_options()(
    "maxSharedMemory", po::value<std::string>(),
    "[OBSOLETE] Limit for MPI shared memory windows. "
    "SDPB doesn't use them any more. See --maxMemory.");

  cmd_line_options.add(basic_options);
  cmd_line_options.add(obsolete_options);
  cmd_line_options.add(parameters.solver.options());

  po::variables_map variables_map;
  try
    {
      po::store(po::parse_command_line(argc, argv, cmd_line_options),
                variables_map);

      if(variables_map.count("help") != 0)
        {
          if(mpi::Rank() == 0)
            {
              program.help_output << program.name << " v"
                                  << SDPB_VERSION_STRING << "\n";
              program.help_output << cmd_line_options << std::endl;
            }
        }
      else if(variables_map.count("version") != 0)
        {
          if(mpi::Rank() == 0)
            {
              // Output() writes to std::cout.
              const boost::io::ios_rdbuf_saver redirect(
                std::cout, program.help_output.rdbuf());
              Output("SDPB ", SDPB_VERSION_STRING);
              Output("Compiler: ", BOOST_COMPILER);
              Output("\nDependencies: ");
              Output("  Boost ", BOOST_LIB_VERSION);
              Output("  FLINT ", FLINT_VERSION);
              Output("  GMP ", gmp_version);
#if defined ARCHIVE_VERSION_STRING
              Output("  ", ARCHIVE_VERSION_STRING);
#elif defined ARCHIVE_LIBRARY_VERSION
              // this macro is defined in older versions, e.g. libarchive 2.0
              Output("  ", ARCHIVE_LIBRARY_VERSION);
#elif defined ARCHIVE_VERSION_ONLY_STRING
              Output("  libarchive ", ARCHIVE_VERSION_ONLY_STRING);
#else
              Output("  libarchive");
#endif
              Output("  libxml ", LIBXML_DOTTED_VERSION);
              Output("  MPFR ", MPFR_VERSION_STRING);
              // MPSolve is used only by spectrum. sdpb doesn't link to it,
              // thus we cannot call mps_get_version().
              Output("  MPSolve ", MPS_MAJOR_VERSION, ".", MPS_MINOR_VERSION,
                     ".", MPS_PATCH_VERSION);
              Output("  oneTBB ", TBB_VERSION_STRING);
              Output("  RapidJSON ", RAPIDJSON_VERSION_STRING);
              // We should also print CBLAS version,
              // but the standard interface cblas.h does not have version macro.
              // Thus, we can print it only for specific implementations.

              // detect OpenBLAS using any OpenBLAS-specific macro from cblas.h
#ifdef OPENBLAS_THREAD
              // e.g.: OpenBLAS 0.3.20 NO_LAPACKE DYNAMIC_ARCH NO_AFFINITY SkylakeX MAX_THREADS=64
              Output("  ", openblas_get_config());
#else
              // TODO print info for other CBLAS implementations
              // (FlexiBLAS, BLIS, Intel MKL...)
              Output("  CBLAS");
#endif
            }
        }
      else
        {
          // A named output is known even if the parameter file is missing.
          const bool named_output = variables_map.count("outDir") != 0;
          if(named_output)
            prepare_out_directory(variables_map["outDir"].as<fs::path>());
          if(variables_map.count("paramFile") != 0)
            {
              param_path = variables_map["paramFile"].as<fs::path>();
              std::ifstream ifs(param_path);
              SDPB_ASSERT(ifs.good(), "Could not open '", param_path);

              po::store(po::parse_config_file(ifs, cmd_line_options),
                        variables_map);
            }

          if(variables_map.count("sdpDir"))
            sdp_path = variables_map["sdpDir"].as<fs::path>();

          // <sdp_path><suffix>
          const auto default_path = [this](const std::string &suffix) {
            auto path = sdp_path;
            if(path.filename() == ".")
              path = path.parent_path();
            path += suffix;
            return path;
          };
          if(!named_output)
            {
              if(variables_map.count("outDir"))
                parameters.out_directory
                  = variables_map["outDir"].as<fs::path>();
              else if(!sdp_path.empty())
                parameters.out_directory = default_path("_out");
              prepare_out_directory(parameters.out_directory);
            }
          po::notify(variables_map);
          SDPB_ASSERT(fs::exists(sdp_path),
                      "sdp directory does not exist:", sdp_path);

          auto &solver = parameters.solver;
          if(variables_map.count("checkpointDir") == 0)
            solver.checkpoint_out = default_path(".ck");
          if(variables_map.count("initialCheckpointDir") == 0)
            solver.checkpoint_in = solver.checkpoint_out;
          else
            parameters.require_initial_checkpoint
              = !solver.checkpoint_in.empty();

          SDPB_ASSERT(program.accepts_sdpa || !is_sdpa(), program.name,
                      " can't use an SDP in SDPA format: ", sdp_path);
          auto &write_solution = parameters.write_solution;
          if(is_sdpa() && variables_map["writeSolution"].defaulted())
            write_solution = Write_Solution("x");
          if(is_sdpa() && (write_solution.vector_y || write_solution.vector_z))
            {
              if(mpi::Rank() == 0)
                SDPB_PRINT_WARNING("--writeSolution: 'y' and 'z' are not "
                                   "available for SDPA problems and will be "
                                   "ignored.");
              write_solution.vector_y = false;
              write_solution.vector_z = false;
            }

          if(mpi::Rank() == 0 && parameters.verbosity >= Verbosity::regular)
            {
              if(variables_map.count("procsPerNode") != 0)
                {
                  SDPB_PRINT_WARNING(
                    "--procsPerNode option is obsolete. The number of "
                    "MPI processes running on a node is determined "
                    "automatically from MPI environment.");
                }
              if(variables_map.count("procGranularity") != 0)
                {
                  SDPB_PRINT_WARNING(
                    "--procGranularity option is obsolete and has no effect. "
                    "Each block belongs to one process.");
                }
              if(variables_map.count("maxSharedMemory") != 0)
                {
                  SDPB_PRINT_WARNING(
                    "--maxSharedMemory option is obsolete and has no effect. "
                    "SDPB doesn't use MPI shared memory windows.");
                }
            }
        }
    }
  catch(po::error &e)
    {
      ReportException(e);
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
}

bool SDPB_App_Parameters::is_valid() const
{
  return !sdp_path.empty();
}

bool SDPB_App_Parameters::is_sdpa() const
{
  auto path = sdp_path;
  if(path.extension() == ".gz")
    path.replace_extension();
  return path.extension() == ".dat" || path.extension() == ".dat-s";
}

std::ostream &operator<<(std::ostream &os, const SDPB_App_Parameters &p)
{
  return os << "SDP directory   : " << p.sdp_path << '\n' << p.parameters;
}
}

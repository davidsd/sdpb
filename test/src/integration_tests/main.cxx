#include "common.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>
#include <iostream>
#include <boost/dll/runtime_symbol_info.hpp>
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/parsers.hpp>

namespace Sdpb
{
#ifndef CATCH_AMALGAMATED_CUSTOM_MAIN
#error "To override main, pass '-D CATCH_AMALGAMATED_CUSTOM_MAIN' to compiler"
#endif

namespace fs = std::filesystem;

namespace
{
// Change working directory to sdpb root
// Allow to run the executable from sdpb/ or sdpb/build/ directory,
// otherwise fail
void set_working_directory()
{
  // if we find this file, we know where we are
  const auto sdp_zip = "test/data/sdp.zip";
  for(const fs::path prefix : {".", ".."})
    {
      if(exists(prefix / sdp_zip))
        {
          fs::current_path(prefix);
          return;
        }
    }

  SDPB_RUNTIME_ERROR("Cannot find '", sdp_zip,
                "'. Please run test executable from root sdpb/ directory "
                "or sdpb/build/ directory");
}
}
}

using namespace Sdpb;

// main() with custom command line option --mpirun,
// based on
// https://github.com/catchorg/Catch2/blob/devel/docs/own-main.md#adding-your-own-command-line-options
int main(int argc, char *argv[])
{
  Catch::Session session; // There must be exactly one instance

  // SDPB executables are in the same directory as integration_tests.
  // argv[0] may have no directory, e.g. if the program is found via PATH.
  Test_Config::build_dir
    = fs::path(boost::dll::program_location().string()).parent_path();
  set_working_directory();

  // Build a new command line parser on top of Catch2's
  using namespace Catch::Clara;
  // sdpb needs two threads per process if there are several processes
  std::string mpirun_str = "mpirun --bind-to none";
  // bind mpirun_command variable to a new option --mpirun
  auto cli = session.cli()
             | Opt(mpirun_str, "mpirun")["--mpirun"](
               "mpirun command, e.g. --mpirun=srun or "
               "--mpirun=\"mpirun --mca btl vader,openib,self\"."
               "By default, --mpirun=\"mpirun --bind-to none\"")
             | Opt(Test_Config::max_sdpb_processes,
                   "processes")["--max-sdpb-processes"](
               "Run sdpb with no more processes than this. By default, one "
               "for every two processors");

  // Now pass the new composite back to Catch2 so it uses that
  session.cli(cli);

  // Let Catch2 (using Clara) parse the command line
  int returnCode = session.applyCommandLine(argc, argv);
  if(returnCode != 0) // Indicates a command line error
    return returnCode;

  Test_Config::mpirun = Command::split(mpirun_str);
  // Check if we can run mpirun
  auto mpirun_help = Test_Config::mpirun + "--help";
  std::error_code ec;
  const int check_mpi = run_command(mpirun_help, {stdin, nullptr, stderr}, ec);
  if(check_mpi != 0)
    {
      std::cout << "Failed to run MPI: " << mpirun_help << std::endl;
      if(ec.value() != 0)
        std::cout << "Error code: " << ec << std::endl;
      else
        std::cout << "Exit code: " << check_mpi << std::endl;
      std::cout << "Please specify mpirun command, e.g.:" << std::endl
                << "./build/integration_tests --mpirun=srun" << std::endl
                << "./build/integration_tests"
                   " --mpirun=\"mpirun --mca btl vader,openib,self\""
                << std::endl;
      return 1;
    }

  // clear output and log directory
  fs::remove_all(Test_Config::test_output_dir());

  return session.run();
}

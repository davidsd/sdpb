#include "sdpb/sdpb_util/BuildString.hxx"
#include "Pmp2sdp_App_Parameters/Pmp2sdp_App_Parameters.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/pmp2sdp/pmp2sdp.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <iostream>
#include <string>

using namespace Sdpb;

int main(int argc, char **argv)
{
  Environment env(argc, argv);

  try
    {
      Pmp2sdp_App_Parameters app_parameters(argc, argv);
      if(!app_parameters.is_valid())
        {
          return 0;
        }
      const auto &parameters = app_parameters.parameters;
      // Print command line
      if(parameters.verbosity >= Verbosity::debug && mpi::Rank() == 0)
        {
          for(const auto &arg : parameters.command_arguments)
            std::cout << arg << " ";
          std::cout << std::endl;
        }

      Environment::set_precision(parameters.precision);

      Timers timers(env, parameters.verbosity);
      Scoped_Timer timer(timers, "pmp2sdp");

      const auto sources = pmp_sources_from_files(
        {app_parameters.input_file}, {},
        [&](const std::filesystem::path &list) {
          check_input_outlives_output(list, parameters);
        });
      const size_t num_blocks = pmp2sdp(env, sources, parameters, timers);
      if(parameters.verbosity >= Verbosity::regular && mpi::Rank() == 0)
        {
          Output("Processed ", num_blocks, " SDP blocks in ",
                 (double)timer.timer().elapsed_milliseconds() / 1000,
                 " seconds, output: ", parameters.output_path.string());
        }

      if(parameters.verbosity >= Verbosity::debug)
        {
          timers.write_profile(parameters.output_path.string()
                               + ".profiling/profiling."
                               + std::to_string(mpi::Rank()));
        }
    }
  catch(std::exception &e)
    {
      std::cerr << "Error: " << e.what() << "\n" << std::flush;
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      std::cerr << "Unknown Error\n" << std::flush;
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
}

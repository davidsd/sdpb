//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#include "SDPB_App_Parameters.hxx"
#include "sdpb/solve/time_and_solve.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdpa_solve/SDP_Solver.hxx"
#include "sdpb/sdpb_version.hxx"
#include "sdpb/sdpb_util/Proc_Meminfo.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

#include <El.hpp>

using namespace Sdpb;

int main(int argc, char **argv)
{
  Environment env(argc, argv, Sigterm_Handling::stop_solver);

  try
    {
      const SDPB_App_Parameters app_parameters(argc, argv, env);
      if(!app_parameters.is_valid())
        {
          return 0;
        }

      const auto &parameters = app_parameters.parameters;
      Environment::set_precision(parameters.solver.precision);
      auto start_time = std::chrono::high_resolution_clock::now();
      if(parameters.verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
        {
          // Print command line
          if(parameters.verbosity >= Verbosity::debug)
            {
              for(const auto &arg : parameters.command_arguments)
                std::cout << arg << " ";
              std::cout << std::endl;
            }
          std::cout << boost::posix_time::second_clock::local_time()
                    << " Start SDPB" << '\n'
                    << "SDPB version: " << SDPB_VERSION_STRING << '\n'
                    << "MPI processes: " << El::mpi::Size()
                    << ", nodes: " << env.num_nodes() << '\n'
                    << app_parameters << std::endl;
        }

      if(parameters.verbosity >= Verbosity::debug)
        {
          if(env.comm_shared_mem.Rank() == 0)
            {
              bool res;
              auto meminfo = Proc_Meminfo::try_read(res, true);
              if(res)
                {
                  El::Output("node=", env.node_index(), ": MemUsed: ",
                             pretty_print_bytes(meminfo.mem_used()));
                }
            }
          // Make sure that we don't allocate anything before printing MemUsed
          El::mpi::Barrier(env.comm_shared_mem);
        }

      if(app_parameters.is_sdpa())
        time_and_solve<Sdpb::Sdpa::SDP_Solver>(env, app_parameters.sdp_path,
                                               parameters, start_time);
      else
        time_and_solve<SDP_Solver>(env, app_parameters.sdp_path, parameters,
                                   start_time);
    }
  catch(std::exception &e)
    {
      El::ReportException(e);
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
}

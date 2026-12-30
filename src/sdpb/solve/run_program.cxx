#include "run_program.hxx"

#include "launch.hxx"
#include "sdpb/sdpb_version.hxx"
#include "sdpb/sdpb_util/Proc_Meminfo.hxx"
#include "sdpb/sdpb_util/ReportException.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

#include <boost/date_time/posix_time/posix_time.hpp>

#include <iostream>

namespace Sdpb
{
int run_program(const Environment &env,
                const std::function<int(const Environment &)> &work)
{
  try
    {
      return work(env);
    }
  catch(std::exception &e)
    {
      ReportException(e);
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
  return 1;
}

int run_program(int argc, char **argv, const SDP_Program &program,
                const std::function<int(const Environment &,
                                        const SDPB_App_Parameters &)> &work)
{
  Environment environment(argc, argv, Sigterm_Handling::stop_solver);

  return run_program(
    environment, [&](const Environment &env) {
      const SDPB_App_Parameters app_parameters(argc, argv, program, env);
      if(!app_parameters.is_valid())
        return 0;

      const auto &parameters = app_parameters.parameters;
      Environment::set_precision(parameters.solver.precision);
      const int total_threads
        = mpi::AllReduce(env.num_threads(), mpi::SUM, mpi::COMM_WORLD);
      if(parameters.verbosity >= Verbosity::regular && mpi::Rank() == 0)
        {
          // Print command line
          if(parameters.verbosity >= Verbosity::debug)
            {
              for(const auto &arg : parameters.command_arguments)
                std::cout << arg << " ";
              std::cout << std::endl;
            }
          std::cout << boost::posix_time::second_clock::local_time()
                    << " Start " << program.name << '\n'
                    << "SDPB version: " << SDPB_VERSION_STRING << '\n'
                    << "MPI processes: " << mpi::Size()
                    << ", nodes: " << env.num_nodes()
                    << ", threads: " << total_threads << '\n'
                    << app_parameters << std::endl;
        }

      warn_if_bound_to_one_core(env);

      if(parameters.verbosity >= Verbosity::debug)
        {
          if(env.comm_shared_mem.Rank() == 0)
            {
              bool res;
              auto meminfo = Proc_Meminfo::try_read(res, true);
              if(res)
                {
                  Output("node=", env.node_index(), ": MemUsed: ",
                         pretty_print_bytes(meminfo.mem_used()));
                }
            }
          // Make sure that we don't allocate anything before printing MemUsed
          mpi::Barrier(env.comm_shared_mem);
        }

      return work(env, app_parameters);
    });
}
}

#include "launch.hxx"

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/share_processors.hxx"

namespace Sdpb
{
namespace
{
constexpr auto how_to_launch
  = "Start one process per socket and let it use all cores of the "
    "socket, e.g. for nodes with 2 sockets of 64 cores:\n"
    "    srun -n $((2 * SLURM_JOB_NUM_NODES)) --ntasks-per-node 2 "
    "--cpus-per-task 64 sdpb ...\n"
    "    mpirun --map-by ppr:1:socket --bind-to socket sdpb ...\n"
    "or one process for the whole computer:\n"
    "    sdpb ...";
}

void check_num_threads(const Environment &env)
{
  const int fewest
    = mpi::AllReduce(env.num_threads(), mpi::MIN, mpi::COMM_WORLD);
  SDPB_ASSERT(
    mpi::Size() == 1 || fewest >= 2,
    "SDPB runs few processes with many threads. If there are several "
    "processes, each needs at least two processors, but one of ",
    mpi::Size(), " has only ", fewest, ".\n", how_to_launch);
}

void warn_if_bound_to_one_core(const Environment &env)
{
  const int num_threads
    = mpi::AllReduce(env.num_threads(), mpi::SUM, env.comm_shared_mem);
  if(mpi::Rank() != 0)
    return;
  // A core has at most two processors
  const int of_launcher = num_processors_of_parent();
  if(num_allowed_processors() <= 2 && num_threads < of_launcher)
    SDPB_PRINT_WARNING("SDPB uses ", num_threads, " of the ", of_launcher,
                       " processors that it could use on this computer, "
                       "because each process is bound to one core.\n",
                       how_to_launch);
}
}

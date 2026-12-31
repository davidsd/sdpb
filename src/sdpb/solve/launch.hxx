#pragma once

#include "sdpb/sdpb_util/Environment.hxx"

// How the processes were started

namespace Sdpb
{
// Fails if there are several processes and one has a single thread: one thread
// of each process exchanges the messages for Q, and others must compute.
// Collective, throws on all processes.
void check_num_threads(const Environment &env);

// mpirun binds each process to one core if nothing else is asked for, and most
// of the computer is idle then. Prints a warning on rank 0 if the processes
// of its node are bound like that and leave processors idle that the launcher
// may use. Collective.
void warn_if_bound_to_one_core(const Environment &env);
}

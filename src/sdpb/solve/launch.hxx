#pragma once

#include "sdpb/sdpb_util/Environment.hxx"

namespace Sdpb
{
// SDPB is fastest with few processes of many threads. But mpirun binds each
// process to one core if nothing else is asked for, and most of the computer
// is idle then. And with one process per core, a process has a single thread.
// Prints a warning on rank 0 in both cases. Collective.
void warn_if_processes_have_one_core(const Environment &env);
}

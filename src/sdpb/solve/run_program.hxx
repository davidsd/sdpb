#pragma once

#include "SDPB_App_Parameters.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <functional>

namespace Sdpb
{
// Run work on all processes and abort them together if it throws.
// The program chooses its signal handling when constructing the environment.
int run_program(const Environment &env,
                const std::function<int(const Environment &)> &work);

// What main() of a program that solves SDPs does around its work: reads the
// command line, sets the precision, writes the head of the log, and ends all
// processes with MPI_Abort after an exception. SIGTERM stops the solver.
// Returns the exit code, which is that of work().
int run_program(int argc, char **argv, const SDP_Program &program,
                const std::function<int(const Environment &,
                                        const SDPB_App_Parameters &)> &work);
}

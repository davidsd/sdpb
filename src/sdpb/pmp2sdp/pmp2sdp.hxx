#pragma once

#include "Pmp2sdp_Parameters.hxx"
#include "sdpb/pmp_read/PMP_Source.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <cstddef>
#include <filesystem>
#include <memory>
#include <vector>

namespace Sdpb
{
// What the pmp2sdp program does after parsing its command line: reads the
// polynomial matrix program from its sources (see PMP_Source), converts
// it, and writes the SDP to parameters.output_path. Collective over all
// ranks, which give the same sources in the same order.
// The sources are read, and the program is converted, at the precision
// parameters.conversion_precision(); at the end the precision is again
// parameters.precision.
// Returns the number of SDP blocks. An exception may be thrown on some
// ranks only (see PMP_Source): the program then ends with MPI_Abort.
size_t pmp2sdp(const Environment &env,
               const std::vector<std::unique_ptr<PMP_Source>> &sources,
               const Pmp2sdp_Parameters &parameters, Timers &timers);

// pmp2sdp() clears the directories that it writes, and an input there would
// be lost, in part before it is read. It checks its sources and the paths in
// the parameters; for other files, such as a list of the sources, the caller
// does.
void check_input_outlives_output(const std::filesystem::path &input,
                                 const Pmp2sdp_Parameters &parameters);
}

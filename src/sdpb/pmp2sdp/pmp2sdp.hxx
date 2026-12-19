#pragma once

#include "Pmp2sdp_Parameters.hxx"
#include "sdpb/pmp_read/PMP_Source.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <cstddef>
#include <memory>
#include <vector>

namespace Sdpb
{
// What the pmp2sdp program does after parsing its command line: reads the
// polynomial matrix program from its sources (see PMP_Source), converts
// it, and writes the SDP to parameters.output_path. Collective over all
// ranks, which give the same sources in the same order.
// Returns the number of SDP blocks. An exception may be thrown on some
// ranks only (see PMP_Source): the program then ends with MPI_Abort.
size_t pmp2sdp(const Environment &env,
               const std::vector<std::unique_ptr<PMP_Source>> &sources,
               const Pmp2sdp_Parameters &parameters, Timers &timers);
}

#pragma once

#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <cstddef>
#include <functional>

namespace Sdpb
{
class Prepared_Output;
struct Basis_Change;
struct Reused_SDP;
struct Output_SDP;
struct Pmp2sdp_Parameters;

// Converts this rank's blocks of the program, and writes each before it
// converts the next one, so that only one has to be in memory. The polynomials
// of a written block are freed. Only blocks of degree 0 scaled by the
// median of the other blocks wait until the end.
// Also writes the working basis, if any.
// Collective.
void convert_and_write_blocks(Prepared_Output output,
                              Polynomial_Matrix_Program &pmp, Output_SDP &sdp,
                              const Pmp2sdp_Parameters &parameters,
                              const Reused_SDP *reuse,
                              Basis_Change *basis_change, size_t num_threads,
                              Timers &timers,
                              const std::function<bool()> &read_more);
}

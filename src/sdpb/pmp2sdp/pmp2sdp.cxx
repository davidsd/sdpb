#include "pmp2sdp.hxx"

#include "output_paths.hxx"
#include "write_sdp.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/pmp_read/pmp_read.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"

namespace Sdpb
{
size_t pmp2sdp(const Environment &env,
               const std::vector<std::unique_ptr<PMP_Source>> &sources,
               const Pmp2sdp_Parameters &parameters, Timers &timers)
{
  check_precision(parameters.precision);
  // Before reading the input, which can take long
  if(El::mpi::Rank() == 0)
    check_output_can_be_replaced(parameters.output_path);
  // The converter's numbers are Elemental's, with a precision of their own
  SDPB_ASSERT(El::Initialized() && El::gmp::Precision() == gmp::Precision(),
              "pmp2sdp() needs Elemental_Environment in place of Environment, "
              "also for set_precision()");

  const auto pmp = read_polynomial_matrix_program(
    env, sources, parameters.max_num_poles, parameters.verbosity, timers);
  const Output_SDP sdp(pmp, parameters.command_arguments, timers);
  write_sdp(parameters.output_path, sdp, pmp, parameters.output_format,
            parameters.zip, timers, parameters.verbosity);
  return sdp.num_blocks;
}
}

#include "pmp2sdp.hxx"

#include "write_sdp.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/pmp_read/pmp_read.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
size_t pmp2sdp(const Environment &env,
               const std::vector<std::unique_ptr<PMP_Source>> &sources,
               const Pmp2sdp_Parameters &parameters, Timers &timers)
{
  const auto precision = Environment::precision();
  SDPB_ASSERT(precision.has_value(), "precision=", parameters.precision,
              " is not set: call Environment::set_precision(",
              parameters.precision, ") first");
  SDPB_ASSERT(precision.value()
                == static_cast<mp_bitcnt_t>(parameters.precision),
              "precision=", parameters.precision,
              " is not the current precision (Environment::set_precision(",
              precision.value(), "))");

  const auto pmp = read_polynomial_matrix_program(
    env, sources, parameters.max_num_poles, parameters.verbosity, timers);
  const Output_SDP sdp(pmp, parameters.command_arguments, timers);
  write_sdp(parameters.output_path, sdp, pmp, parameters.output_format,
            parameters.zip, timers, parameters.verbosity);
  return sdp.num_blocks;
}
}

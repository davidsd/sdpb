#include "pmp2sdp.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "SDP_Block_Writer.hxx"
#include "output_paths.hxx"
#include "Output_SDP/convert_blocks.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/matrix/resources.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/pmp/normalization_or_trivial.hxx"
#include "sdpb/pmp_read/PMP_Reader.hxx"
#include "sdpb/sdpb_util/malloc_trim.hxx"

#include <memory>
#include <optional>
#include <utility>

namespace Sdpb
{
namespace
{
// If a = c n, the normalization makes the objective equal to c. Set it
// aside before changing basis or eliminating a component. Otherwise even
// rounding the division to get c can leave a nonzero objective in the SDP.
BigFloat take_constant_objective(Polynomial_Matrix_Program &pmp)
{
  const auto n
    = normalization_or_trivial(pmp.normalization, pmp.objective.size());
  auto &a = pmp.objective;
  const auto m = max_normalization_index(n);
  if(a.at(m).Sign() == 0 || !is_constant_objective(a, n, m))
    return 0;
  const BigFloat constant = a[m] / n[m];
  for(auto &x : a)
    x.Zero();
  return constant;
}
}

size_t pmp2sdp(const Environment &env,
               const std::vector<std::unique_ptr<PMP_Source>> &sources,
               const Pmp2sdp_Parameters &parameters, Timers &timers)
{
  check_precision(parameters.precision);
  check_inputs_outlive_output(sources, parameters);
  PMP_Reader reader(env, sources, parameters.max_num_poles,
                    parameters.verbosity, timers, {});
  auto &pmp = reader.program;
  // Ranks sharing an input need all sizes to divide the sampling work.
  if(pmp.group_comm->value.Size() > 1)
    reader.read_all();
  malloc_trim();
  const Thread_Limit thread_limit(env.num_threads());
  const auto constant = take_constant_objective(pmp);
  auto sdp = Output_SDP::header(pmp, parameters.command_arguments);
  if(constant.Sign() != 0)
    sdp.objective_const = constant;

  SDP_Block_Writer writer(Prepared_Output(parameters.output_path, timers),
                          pmp.num_matrices, parameters.output_format,
                          parameters.zip, parameters.precision, timers);
  std::vector<PVM_Info> blocks;
  convert_blocks(
    pmp,
    is_nontrivial(pmp.normalization) ? &pmp.normalization.value() : nullptr,
    timers,
    [&](const size_t i, Dual_Constraint_Group &&group) {
      auto &m = pmp.matrices.at(i);
      blocks.emplace_back(m, group.block_index, pmp.block_paths.at(i));
      for(size_t r = 0; r < m.polynomials.Height(); ++r)
        for(size_t c = 0; c < m.polynomials.Width(); ++c)
          Polynomial_Vector().swap(m.polynomials(r, c));
      writer.write_block(group);
    },
    [&] { return reader.read_next(); });
  writer.finish(sdp, blocks, parameters.verbosity);
  return sdp.num_blocks;
}
}

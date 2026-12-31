#include "pmp2sdp.hxx"
#include "Output_SDP/convert_blocks.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "Precision_Scope.hxx"
#include "Reused_SDP.hxx"
#include "SDP_Block_Writer.hxx"
#include "apply_encoding_points.hxx"
#include "convert_and_write_blocks.hxx"
#include "make_problem_record.hxx"
#include "output_paths.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "truncate_precision.hxx"
#include "working_basis/Basis_Change.hxx"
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

void set_objective_and_points(Output_SDP &sdp, const BigFloat &constant,
                              const Pmp2sdp_Parameters &parameters,
                              const std::optional<Basis_Change> &basis_change)
{
  if(constant.Sign() != 0)
    {
      sdp.objective_const = constant;
      truncate_precision(sdp.objective_const, parameters.precision);
    }
  if(mpi::Rank() == 0)
    {
      sdp.points = describe_points(parameters);
      if(basis_change.has_value())
        sdp.working_basis_hash = hash_of_file(basis_change->basis_file);
    }
}
}

size_t pmp2sdp(const Environment &env,
               const std::vector<std::unique_ptr<PMP_Source>> &sources,
               const Pmp2sdp_Parameters &requested, Timers &timers)
{
  auto parameters = requested;
  parameters.check_precision();
  parameters.validate();

  check_inputs_outlive_output(sources, parameters);
  std::unique_ptr<Reused_SDP> reuse;
  if(!parameters.reuse_sdp.empty())
    {
      reuse = std::make_unique<Reused_SDP>(parameters);
      parameters = with_basis_of(*reuse, std::move(parameters));
    }
  // A reused working basis also determines the working precision.
  const Precision_Scope precision_scope(parameters.conversion_precision());
  std::optional<Given_Working_Basis> given_basis;
  if(const auto *other
     = std::get_if<Working_Basis_Of_SDP>(&parameters.working_basis))
    given_basis = read_given_working_basis(*other, reuse.get());
  PMP_Reader reader(env, sources, parameters.max_num_poles,
                    parameters.verbosity, timers,
                    [&](const std::string &name) {
                      return reuse ? reuse->num_matrices(name) : std::nullopt;
                    });
  auto &pmp = reader.program;
  // Changing basis uses the full set. Ranks sharing an input need every
  // matrix's dimensions before assigning the sampling teams.
  if(parameters.has_working_basis() || pmp.group_comm->value.Size() > 1)
    reader.read_all();
  // Return the reader's temporary storage without waiting for other ranks.
  malloc_trim();
  if(reuse)
    reuse->set_new_block_mapping(pmp, parameters);
  const size_t num_threads = env.num_threads();
  const Thread_Limit thread_limit(num_threads);

  const auto constant = take_constant_objective(pmp);
  Block_Encoding encoding(parameters);
  encoding.apply(pmp, 0, timers);
  std::optional<Basis_Change> basis_change;
  if(parameters.has_working_basis())
    basis_change = change_to_working_basis(pmp, parameters, given_basis,
                                           reuse.get(), num_threads, timers);

  Prepared_Output output(parameters.output_path, timers);
  Output_SDP sdp(pmp, parameters, reuse.get());
  set_objective_and_points(sdp, constant, parameters, basis_change);
  convert_and_write_blocks(
    std::move(output), pmp, sdp, parameters, reuse.get(),
    basis_change.has_value() ? &basis_change.value() : nullptr, num_threads,
    timers, [&] {
      const auto first = pmp.matrices.size();
      if(!reader.read_next())
        return false;
      if(first == pmp.matrices.size())
        return true;
      Scoped_Timer source_timer(
        timers,
        "source_at_block_"
          + std::to_string(pmp.matrix_index_local_to_global.at(first)));
      encoding.apply(pmp, first, timers);
      sdp.check_block_precision(pmp, first, parameters);
      return true;
    });
  encoding.report();
  return sdp.num_blocks;
}
}

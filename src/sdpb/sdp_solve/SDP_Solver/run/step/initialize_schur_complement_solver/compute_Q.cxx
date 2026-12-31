#include "initialize_schur_complement_solver.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/matrix/resources.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
namespace
{
// The memory for work on several blocks of the Schur complement at the same
// time: what is left below --maxMemory. Forming Q comes next and needs the
// residues of schur_off_diagonal, so at least as much must be there.
size_t
get_memory_for_blocks_in_work(const SDP &sdp,
                              const Block_Diagonal_Matrix &schur_complement)
{
  const size_t schur_off_diagonal_bytes
    = get_heap_allocated_bytes(sdp.free_var_matrix);
  // The factors and schur_off_diagonal, which stay
  const size_t result_bytes
    = get_heap_allocated_bytes(schur_complement) + schur_off_diagonal_bytes;
  const size_t available = get_available_matrix_memory();
  return std::max(available - std::min(available, result_bytes),
                  schur_off_diagonal_bytes);
}

// schur_complement = L L^T,
// schur_off_diagonal = L^{-1} B
void initialize_schur_off_diagonal(
  const Environment &env, const SDP &sdp, const Block_Info &block_info,
  Block_Diagonal_Matrix &schur_complement, Block_Matrix &schur_off_diagonal,
  Schur_Complement_Cholesky &schur_complement_cholesky,
  std::vector<std::optional<Inverse_Precision>> &inverse_precision,
  const std::optional<Factor_Accuracy> &accuracy, Timers &timers,
  const Verbosity verbosity)
{
  Scoped_Timer timer(timers, "schur_off_diagonal");

  const size_t num_blocks_local = schur_complement.blocks.size();
  schur_complement_cholesky.blocks.resize(num_blocks_local);
  schur_off_diagonal.blocks.resize(num_blocks_local);
  inverse_precision.resize(num_blocks_local);

  std::vector<size_t> bytes_in_work;
  for(const auto &block : schur_complement.blocks)
    bytes_in_work.push_back(estimate_bytes_to_factor(block));

  rethrow_on_all_processes(
    "Cholesky decomposition of the Schur complement", [&] {
      const size_t budget
        = get_memory_for_blocks_in_work(sdp, schur_complement);
      parallel_for_within_budget(
        bytes_in_work, budget, [&](const size_t block) {
          const auto &B_block = sdp.free_var_matrix.blocks[block];
          auto &cholesky_block = schur_complement_cholesky.blocks[block];
          try
            {
              cholesky_block = Schur_Cholesky_Factor(
                schur_complement.blocks[block], B_block.row_order(),
                inverse_precision[block], accuracy);
            }
          catch(const Not_Positive_Definite &e)
            {
              throw Higher_Precision_Needed(
                Precision_Failure_Reason::cholesky_schur,
                block_info.block_indices.at(block), e.what());
            }
          catch(std::exception &e)
            {
              SDPB_RUNTIME_ERROR(
                "Error when computing Cholesky decomposition of block_",
                block_info.block_indices.at(block), ": ", e.what());
            }
          schur_complement.blocks[block] = Matrix();
          inverse_precision[block] = cholesky_block.inverse_precision();

          schur_off_diagonal.blocks[block]
            = cholesky_block.lower_triangular_solve(B_block);
          // From now on we solve only for vectors
          cholesky_block.drop_inverse();
        });
    });
  timer.stop();
  if(verbosity >= Verbosity::debug)
    for(size_t block = 0; block < num_blocks_local; ++block)
      {
        const int retries
          = schur_complement_cholesky.blocks.at(block).num_retries();
        if(retries > 0)
          Output("Schur block ", block_info.block_indices.at(block),
                 " factored again, retries = ", retries);
      }
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(
        env, "schur_complement_cholesky",
        get_allocated_bytes(schur_complement_cholesky));
      print_allocation_message_per_node(
        env, "schur_off_diagonal", get_allocated_bytes(schur_off_diagonal));
    }
}
}

// Q = P^T P = (L^{-1} B)^T (L^{-1} B) = schur_off_diagonal^T schur_off_diagonal
void compute_Q(
  const Environment &env, const SDP &sdp, const Block_Info &block_info,
  Block_Diagonal_Matrix &schur_complement, Block_Matrix &schur_off_diagonal,
  Schur_Complement_Cholesky &schur_complement_cholesky,
  std::vector<std::optional<Inverse_Precision>> &inverse_precision,
  const std::optional<Factor_Accuracy> &accuracy, Q_Cholesky &Q,
  Timers &timers, const Verbosity verbosity)
{
  Scoped_Timer timer(timers, "Q");

  initialize_schur_off_diagonal(
    env, sdp, block_info, schur_complement, schur_off_diagonal,
    schur_complement_cholesky, inverse_precision, accuracy, timers, verbosity);

  Scoped_Timer syrk_timer(timers, "syrk");
  Q.syrk(schur_off_diagonal.blocks,
         accuracy ? std::optional(accuracy->Q_bits()) : std::nullopt);
}
}

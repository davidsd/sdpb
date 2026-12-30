#include "initialize_schur_complement_solver.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
namespace
{
// schur_complement = L L^T,
// schur_off_diagonal = L^{-1} B
void initialize_schur_off_diagonal(
  const Environment &env, const SDP &sdp, const Block_Info &block_info,
  const Block_Diagonal_Matrix &schur_complement,
  Block_Matrix &schur_off_diagonal,
  Schur_Complement_Cholesky &schur_complement_cholesky,
  std::vector<std::optional<int>> &schur_inverse_words, Timers &timers,
  const Verbosity verbosity)
{
  Scoped_Timer timer(timers, "schur_off_diagonal");

  const size_t num_blocks_local = schur_complement.blocks.size();
  schur_complement_cholesky.blocks.resize(num_blocks_local);
  schur_off_diagonal.blocks.resize(num_blocks_local);
  schur_inverse_words.resize(num_blocks_local);

  rethrow_on_all_processes(
    "Cholesky decomposition of the Schur complement", [&] {
      parallel_for(num_blocks_local, [&](const size_t block) {
        const auto &B_block = sdp.free_var_matrix.blocks[block];
        auto &cholesky_block = schur_complement_cholesky.blocks[block];
        try
          {
            cholesky_block = Schur_Cholesky_Factor(
              schur_complement.blocks[block], B_block.row_order(),
              schur_inverse_words[block]);
          }
        catch(std::exception &e)
          {
            SDPB_RUNTIME_ERROR(
              "Error when computing Cholesky decomposition of block_",
              block_info.block_indices.at(block), ": ", e.what());
          }
        schur_inverse_words[block] = cholesky_block.num_inverse_words();

        schur_off_diagonal.blocks[block]
          = cholesky_block.lower_triangular_solve(B_block);
        // From now on we solve only for vectors
        cholesky_block.drop_inverse();
      });
    });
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
void compute_Q(const Environment &env, const SDP &sdp,
               const Block_Info &block_info,
               const Block_Diagonal_Matrix &schur_complement,
               Block_Matrix &schur_off_diagonal,
               Schur_Complement_Cholesky &schur_complement_cholesky,
               std::vector<std::optional<int>> &schur_inverse_words,
               Q_Cholesky &Q, Timers &timers, const Verbosity verbosity)
{
  Scoped_Timer timer(timers, "Q");

  initialize_schur_off_diagonal(env, sdp, block_info, schur_complement,
                                schur_off_diagonal, schur_complement_cholesky,
                                schur_inverse_words, timers, verbosity);

  Scoped_Timer syrk_timer(timers, "syrk");
  Q.syrk(schur_off_diagonal.blocks);
}
}

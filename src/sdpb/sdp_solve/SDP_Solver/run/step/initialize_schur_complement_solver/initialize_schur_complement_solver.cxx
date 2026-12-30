#include "initialize_schur_complement_solver.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"

namespace Sdpb
{
// Compute the quantities needed to solve the Schur complement
// equation
//
// {{S, -B}, {B^T, 0}} . {dx, dy} = {r, s}
//
// (where S = SchurComplement, B = FreeVarMatrix), using the method
// described in the manual:
//
// - Compute S using BilinearPairingsXInv and BilinearPairingsY.
//
// - Compute the Cholesky decomposition S = L L^T.
//
// - Compute
//
//   - SchurOffDiagonal = L^{-1} B
//   - Q = (L^{-1} B)^T (L^{-1} B), summed over all blocks
//
// - Compute the Cholesky decomposition of Q.
//
// This data is sufficient to efficiently solve the above equation for
// a given r,s.
//
// Inputs:
// - BilinearPairingsXInv, BilinearPairingsY (these are members of
//   SDPSolver, but we include them as arguments to emphasize that
//   they must be computed first)
// Workspace (members of SDPSolver which are modified by this method
// and not used later):
// - SchurComplement
// Outputs (members of SDPSolver which are modified by this method and
// used later):
// - SchurComplementCholesky
// - SchurOffDiagonal
//

void initialize_schur_complement_solver(
  const Environment &env, const Block_Info &block_info, const SDP &sdp,
  const Paired_Block_Diagonal_Matrix &A_X_inv,
  const Paired_Block_Diagonal_Matrix &A_Y,
  Schur_Complement_Cholesky &schur_complement_cholesky,
  std::vector<std::optional<int>> &schur_inverse_words,
  Block_Matrix &schur_off_diagonal, Q_Cholesky &Q, Timers &timers,
  const Verbosity verbosity)
{
  Scoped_Timer initialize_timer(timers, "initializeSchurComplementSolver");
  // The Schur complement matrix S: a Block_Diagonal_Matrix with one
  // block for each 0 <= j < J.  SchurComplement.blocks[j] has dimension
  // (d_j+1)*m_j*(m_j+1)/2
  //
  Block_Diagonal_Matrix schur_complement(block_info.schur_block_sizes(),
                                         block_info.block_indices);
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(env, "schur_complement",
                                        get_allocated_bytes(schur_complement));
    }
  compute_schur_complement(block_info, A_X_inv, A_Y, schur_complement, timers);

  compute_Q(env, sdp, block_info, schur_complement, schur_off_diagonal,
            schur_complement_cholesky, schur_inverse_words, Q, timers,
            verbosity);

  Scoped_Timer Cholesky_timer(timers, "Cholesky_Q");
  Q.cholesky();
}
}

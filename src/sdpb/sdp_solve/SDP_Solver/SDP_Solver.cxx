#include "../SDP_Solver.hxx"
#include "initial_point.hxx"

#include <utility>

namespace Sdpb
{
SDP_Solver::SDP_Solver(const Solver_Parameters &parameters,
                       const Verbosity &verbosity,
                       const bool &require_initial_checkpoint,
                       const Block_Info &block_info, const SDP &sdp,
                       std::optional<Solver_State> start)
    : x(start ? std::move(start->x)
              : Block_Vector(block_info.schur_block_sizes(),
                             block_info.block_indices)),
      X(start
          ? std::move(start->X)
          : Paired_Block_Diagonal_Matrix(block_info.psd_matrix_block_sizes(),
                                         block_info.block_indices)),
      y(start ? std::move(start->y)
              : Matrix(sdp.dual_objective_b.Height(), 1)),
      Y(start ? std::move(start->Y) : Paired_Block_Diagonal_Matrix(X)),
      problem(sdp.problem),
      primal_residues(X),
      dual_residues(block_info.schur_block_sizes(), block_info.block_indices)
{
  if(start.has_value())
    {
      check_and_rescale_start(start->problem, block_info, verbosity, sdp);
      direction_accuracy = start->direction_accuracy;
    }
  else if(!load_checkpoint(parameters.checkpoint_in, block_info, verbosity,
                           require_initial_checkpoint, sdp))
    {
      X.set_zero();
      Y.set_zero();
      x.set_zero();
      Zero(y);

      // X = \Omega_p I
      X.add_diagonal(parameters.initial_matrix_scale_primal);
      // Y = \Omega_d I
      Y.add_diagonal(parameters.initial_matrix_scale_dual);
      apply_initial_scale_log2(sdp.initial_scale_log2,
                               block_info.block_indices, sdp.dual_objective_b,
                               X, Y);
      cold_start = true;
    }
  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      const size_t num_blocks = block_info.num_points.size();
      size_t primal_dimension = 0;
      for(size_t i = 0; i < num_blocks; ++i)
        primal_dimension += block_info.get_schur_block_size(i);
      const size_t dual_dimension = sdp.dual_objective_b.Height();
      Output("Initialize SDP solver"
             "\n\tprimal dimension: ",
             primal_dimension, "\n\tdual dimension: ", dual_dimension,
             "\n\tSDP blocks: ", num_blocks);
    }
}
}

#include "../SDP_Solver.hxx"

#include <utility>

namespace Sdpb
{
namespace Sdpa
{
SDP_Solver::SDP_Solver(const Solver_Parameters &parameters,
                       const Verbosity &verbosity,
                       const bool &require_initial_checkpoint,
                       const Block_Info &block_info,
                       std::optional<Solver_State> start)
    : x(start ? std::move(start->x) : Matrix(block_info.primal_dimension, 1)),
      X(start ? std::move(start->X)
              : Block_Diagonal_Matrix(block_info.block_dimensions,
                                      block_info.block_indices)),
      Y(start ? std::move(start->Y) : Block_Diagonal_Matrix(X)),
      primal_residues(X),
      dual_residues(x)
{
  if(!start.has_value()
     && !load_checkpoint(parameters.checkpoint_in, block_info, verbosity,
                         require_initial_checkpoint))
    {
      X.set_zero();
      Y.set_zero();
      Zero(x);

      // X = \Omega_p I
      X.add_diagonal(parameters.initial_matrix_scale_primal);
      // Y = \Omega_d I
      Y.add_diagonal(parameters.initial_matrix_scale_dual);
    }
  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      Output(
        "Initialize SDP solver"
        "\n\tprimal dimension: ",
        block_info.primal_dimension, // "\n\tdual dimension: ", dual_dimension,
        "\n\tSDP blocks: ", block_info.num_blocks());
    }
}
}
}

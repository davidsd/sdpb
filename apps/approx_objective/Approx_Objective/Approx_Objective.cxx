#include "approx_objective/Approx_Objective.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/compute_search_direction/compute_search_direction.hxx"

namespace Sdpb
{
// Variations at fixed A (Navigator Function, arXiv:2104.09518).
// Write r = dB y - dc and s = db - dB^T x. The linear term is
// dconst + db.y - r.x and the quadratic term is (s.dy - r.dx)/2.
// The two B matrices can have different sparsity and row orders. Apply
// each in original coordinates instead of forming a dense difference.
Approx_Objective::Approx_Objective(const SDP &sdp, const SDP &new_sdp,
                                   const Solver_State &state,
                                   const std::optional<Schur_Factors> &factors)
{
  const auto &x = state.x;
  const auto &y = state.y;
  Matrix db = new_sdp.dual_objective_b;
  db -= sdp.dual_objective_b;
  Block_Vector r = sdp.primal_objective_c;
  r -= new_sdp.primal_objective_c;
  parallel_for(r.blocks.size(), [&](const size_t i) {
    Gemv(Orientation::NORMAL, BigFloat(1), new_sdp.free_var_matrix.blocks[i],
         y, BigFloat(1), r.blocks[i]);
    Gemv(Orientation::NORMAL, BigFloat(-1), sdp.free_var_matrix.blocks[i], y,
         BigFloat(1), r.blocks[i]);
  });
  d_objective
    = new_sdp.objective_const - sdp.objective_const + Dotu(db, y) - dotu(r, x);
  objective
    = sdp.objective_const + Dotu(sdp.dual_objective_b, y) + d_objective;
  if(!factors)
    return;

  // solve_schur_complement_equation sums the contributions to s. Count
  // the replicated db only once, including in the final scalar product.
  std::vector<Matrix> terms(x.blocks.size());
  parallel_for(terms.size(), [&](const size_t i) {
    terms[i] = Matrix(db.Height(), 1);
    Gemv(Orientation::TRANSPOSE, BigFloat(1), sdp.free_var_matrix.blocks[i],
         x.blocks[i], BigFloat(0), terms[i]);
    Gemv(Orientation::TRANSPOSE, BigFloat(-1),
         new_sdp.free_var_matrix.blocks[i], x.blocks[i], BigFloat(1),
         terms[i]);
  });
  Matrix s = Sum(terms, db.Height());
  if(mpi::Rank() == 0)
    s += db;
  Block_Vector dx = r;
  Matrix dy = s;
  solve_schur_complement_equation(factors->schur_complement_cholesky,
                                  factors->schur_off_diagonal, factors->Q, dx,
                                  dy);
  const BigFloat s_dy = mpi::AllReduce(Dotu(s, dy));
  dd_objective = (s_dy - dotu(r, dx)) / 2;
  objective += *dd_objective;
}
}

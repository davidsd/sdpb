#include "compute_residues_and_objectives.hxx"
#include "sdpb/sdpa_solve/SDP.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
namespace Sdpa
{
void compute_objectives(const SDP &sdp, const Matrix &x,
                        const Block_Diagonal_Matrix &Y,
                        BigFloat &primal_objective, BigFloat &dual_objective,
                        BigFloat &duality_gap, Timers &timers)
{
  Scoped_Timer objectives_timer(timers, "objectives");
  // P-obj = c_0 + c.x
  primal_objective = sdp.objective_const + Dotu(sdp.primal_objective_c, x);
  // D-obj = c_0 + Tr(F_0 * Y)
  dual_objective = sdp.objective_const + dotu(sdp.sdp_block_F_0, Y);

  duality_gap
    = Abs(primal_objective - dual_objective)
      / Max(Abs(primal_objective) + Abs(dual_objective), BigFloat(1));
}
}
}

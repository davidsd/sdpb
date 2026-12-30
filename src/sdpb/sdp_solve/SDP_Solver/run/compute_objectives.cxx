#include "compute_objectives.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
void compute_objectives(const SDP &sdp, const Block_Vector &x, const Matrix &y,
                        BigFloat &primal_objective, BigFloat &dual_objective,
                        BigFloat &duality_gap, Timers &timers)
{
  Scoped_Timer objectives_timer(timers, "objectives");
  primal_objective = sdp.objective_const + dotu(sdp.primal_objective_c, x);
  dual_objective = sdp.objective_const + Dotu(sdp.dual_objective_b, y);

  duality_gap
    = Abs(primal_objective - dual_objective)
      / Max(Abs(primal_objective) + Abs(dual_objective), BigFloat(1));
}
}

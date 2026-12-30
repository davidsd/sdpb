#pragma once

#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
void compute_objectives(const SDP &sdp, const Block_Vector &x, const Matrix &y,
                        BigFloat &primal_objective, BigFloat &dual_objective,
                        BigFloat &duality_gap, Timers &timers);
}

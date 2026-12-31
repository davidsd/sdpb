#pragma once

#include "sdpb/sdpa_solve/SDP.hxx"

namespace Sdpb::Sdpa
{
// Collective. Return the same errors and objectives on all processes.
void compute_dual_residues_and_error(const SDP &sdp,
                                     const Block_Diagonal_Matrix &Y,
                                     Matrix &dual_residues,
                                     BigFloat &dual_error, Timers &timers);
void compute_objectives(const SDP &sdp, const Matrix &x,
                        const Block_Diagonal_Matrix &Y,
                        BigFloat &primal_objective, BigFloat &dual_objective,
                        BigFloat &duality_gap, Timers &timers);
void compute_primal_residues_and_error(const SDP &sdp, const Matrix &x,
                                       const Block_Diagonal_Matrix &X,
                                       Block_Diagonal_Matrix &primal_residues,
                                       BigFloat &primal_error, Timers &timers);
}

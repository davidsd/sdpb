#pragma once

#include "sdpb/sdpb_util/mpi.hxx"
#include "../Dual_Constraint_Group.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstdint>
#include <vector>

// SDPB's start on an SDP written at encoding points (--encodingPoints).
//
// SDPB starts at X = Omega_p 1, Y = Omega_d 1, x = 0, y = 0, and users choose
// the Omegas for SDPs written at the sample points. At the encoding points the
// rows of B and c are many orders of magnitude smaller (50 orders for the 3d
// Ising model with the stress tensor and 253 components, and not the same for
// each block), while the bilinear bases stay orthonormal, so that the A_p
// keep their size. Multiplying a block's rows of B and c by s gives the same
// constraint with that block's x and X divided by s and its Y multiplied by s.
// So the start that corresponds to the usual one is
//
//   X_b = Omega_p 2^e_b,  Y_b = Omega_d 2^-e_b
//
// for each block b, with 2^e_b the ratio of the block's scale at its sample
// points to that at its encoding points:
//
//   e_b = round( median_n [ log2 C_n - log2 C'_n ] + log2 S' - log2 S ),
//
// C_n the largest |entry| of column n of [c | B] and S the size of the A_p
// (Block_Scale) at the sample points, C'_n and S' those of the block as it is
// written. The median, so that one column that cancels almost to zero does
// not move it. Started from X = Omega_p 1 instead, SDPB never moves.
//
// The e_b are written to control.json ("initial_scale_log2"). SDPB applies
// them if the objective b has a nonzero entry: a feasibility problem, b = 0,
// sets no scale for x.

namespace Sdpb
{
Block_Scale block_scale(const Dual_Constraint_Group &group);

// e_b of a block as it is written; 0 if it has no scale at its sample points,
// or no column that is nonzero in both
int64_t compute_initial_scale_log2(const Dual_Constraint_Group &group);

// Each element is given by one rank, and zero on the others: all of them, on
// all ranks
std::vector<int64_t>
gather_initial_scale_log2(std::vector<int64_t> initial_scale_log2,
                          const mpi::Comm &comm = mpi::COMM_WORLD);

// The median; of an even number of values, the mean of the middle two
double median(std::vector<double> values);

struct Basis_Change;
struct Output_SDP;
struct Reused_SDP;
struct Pmp2sdp_Parameters;
struct Polynomial_Matrix_Program;

// Combine the converted blocks' scales with those of the reused blocks
// and the working basis. Collective.
void set_initial_scale(Output_SDP &sdp,
                       const std::vector<int64_t> &converted_scale_log2,
                       const Polynomial_Matrix_Program &pmp,
                       const Reused_SDP *reuse, Basis_Change *basis_change,
                       const Pmp2sdp_Parameters &parameters);
}

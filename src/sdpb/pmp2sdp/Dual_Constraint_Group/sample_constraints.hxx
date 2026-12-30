#pragma once

#include "sdpb/sdpb_util/mpi.hxx"
#include "../Dual_Constraint_Group.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

namespace Sdpb
{
// Sets the group's constraint_constants c and constraint_matrix B to the
// block's samples: for each pair r <= s and sample point x_k with scaling s_k,
//
//   c = s_k p'_0(x_k),  B_n = -s_k p'_(n+1)(x_k),
//
// p' the polynomial vectors solved for the normalization
// (Normalized_Polynomials; normalization: nullptr for (1, 0, ..., 0)).
//
// The ranks of comm evaluate the polynomials together: the owner of the block
// calls this, and the others help_sample_constraints(). The result does not
// depend on their number. The owner uses all threads that a Thread_Limit
// (sdpb/matrix/resources.hxx) allows, whatever num_threads is.
// A block given by its values at the sample points needs no evaluation: comm
// is this rank alone, and it uses num_threads threads.
void sample_constraints(const Polynomial_Vector_Matrix &m,
                        const std::vector<BigFloat> *normalization,
                        const mpi::Comm &comm, size_t num_threads,
                        Dual_Constraint_Group &group);

// The part of a rank of comm that does not have the block, which is rank
// owner's. Collective with the owner's sample_constraints().
void help_sample_constraints(const mpi::Comm &comm, int owner);
}

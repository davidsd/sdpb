#include "compute_residues_and_objectives.hxx"

namespace Sdpb
{
namespace Sdpa
{
// dual_residues[p] = c[p] - F[p,a,b] Y[a,b]
void compute_dual_residues_and_error(const SDP &sdp,
                                     const Block_Diagonal_Matrix &Y,
                                     Matrix &dual_residues,
                                     BigFloat &dual_error, Timers &timers)
{
  Scoped_Timer dual_residues_timer(timers, "computeDualResidues");
  dual_residues = sdp.local_traces(Y);
  AllReduce(dual_residues, mpi::COMM_WORLD);
  dual_residues *= BigFloat(-1);
  dual_residues += sdp.primal_objective_c;
  dual_error = MaxAbs(dual_residues);
}
}
}

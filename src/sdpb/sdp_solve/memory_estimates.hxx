#pragma once

#include "Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "Block_Info.hxx"
#include "SDP.hxx"
#include "SDP_Solver.hxx"
#include "sdpb/sdpb_util/memory_estimates.hxx"

namespace Sdpb
{
template <class Derived>
size_t get_heap_allocated_bytes(const Abstract_Block_Matrix<Derived> &m)
{
  return get_heap_allocated_bytes(m.blocks);
}
inline size_t get_heap_allocated_bytes(const Block_Matrix &m)
{
  return get_heap_allocated_bytes(m.blocks);
}
inline size_t get_heap_allocated_bytes(const Block_Diagonal_Cholesky &L)
{
  return get_heap_allocated_bytes(L.blocks);
}
inline size_t get_heap_allocated_bytes(const Schur_Complement_Cholesky &L)
{
  return get_heap_allocated_bytes(L.blocks);
}
inline size_t get_heap_allocated_bytes(const SDP &sdp)
{
  size_t res = get_heap_allocated_bytes(sdp.bases_blocks)
               + get_heap_allocated_bytes(sdp.bilinear_bases)
               + get_heap_allocated_bytes(sdp.dual_objective_b)
               + get_heap_allocated_bytes(sdp.free_var_matrix)
               + get_heap_allocated_bytes(sdp.objective_const)
               + get_heap_allocated_bytes(sdp.primal_objective_c);
  if(sdp.normalization.has_value())
    res += get_heap_allocated_bytes(sdp.normalization.value());
  return res;
}
inline size_t get_heap_allocated_bytes(const SDP_Solver &solver)
{
  return get_heap_allocated_bytes(solver.dual_error)
         + get_heap_allocated_bytes(solver.dual_objective)
         + get_heap_allocated_bytes(solver.dual_residues)
         + get_heap_allocated_bytes(solver.duality_gap)
         + get_heap_allocated_bytes(solver.primal_error_p)
         + get_heap_allocated_bytes(solver.primal_objective)
         + get_heap_allocated_bytes(solver.primal_residues)
         + get_heap_allocated_bytes(solver.x)
         + get_heap_allocated_bytes(solver.y)
         + get_heap_allocated_bytes(solver.primal_error_P)
         + get_heap_allocated_bytes(solver.X)
         + get_heap_allocated_bytes(solver.Y);
}
}

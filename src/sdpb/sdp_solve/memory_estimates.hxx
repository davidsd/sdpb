#pragma once

#include "Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "Block_Info.hxx"
#include "SDP.hxx"
#include "SDP_Solver.hxx"
#include "sdpb/sdpb_util/memory_estimates.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

#include <algorithm>
#include <cmath>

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
inline size_t get_heap_allocated_bytes(const SDP_Working_Basis::Entry &entry)
{
  return mpz_size(entry.mantissa.get_mpz_t()) * sizeof(mp_limb_t);
}
inline size_t get_heap_allocated_bytes(const SDP &sdp)
{
  size_t res = get_heap_allocated_bytes(sdp.bases_blocks)
               + get_heap_allocated_bytes(sdp.bilinear_bases)
               + get_heap_allocated_bytes(sdp.dual_objective_b)
               + get_heap_allocated_bytes(sdp.free_var_matrix)
               + get_heap_allocated_bytes(sdp.objective_const)
               + get_heap_allocated_bytes(sdp.primal_objective_c);
  if(const auto &basis = sdp.working_basis)
    {
      if(const auto &factors = basis->encoding_scaling_factors)
        res += get_heap_allocated_bytes(*factors);
      if(const auto &rows = basis->cached_matrix)
        res += get_heap_allocated_bytes(*rows);
    }
  if(sdp.normalization.has_value())
    for(const auto &value : sdp.normalization->values)
      res += sizeof(value) + value.capacity() + 1;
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

// An estimate, not a bound, of the memory that this process needs in the
// largest stage of a step. SDP and solver are measured, the matrices of a step
// follow from the sizes of the blocks. We assume that all processes have equal
// shares of Q. With this much memory we work on fewer blocks of S at the same
// time than there are threads, see compute_Q().
//
// Usually a process holds more, up to about twice as much, since it keeps free
// pieces for later use, see Memory_Pool.
inline size_t
estimate_needed_bytes(const Environment &env, const Block_Info &block_info,
                      const SDP &sdp, const SDP_Solver &solver)
{
  // Elements of matrices that are as large as X, A_Y, B and S, and of the
  // largest block of S
  double psd = 0, pairings = 0, B = 0, S = 0, largest_S = 0;
  const auto pairing_sizes = block_info.bilinear_pairing_block_sizes();
  for(const auto &X_block : solver.X.blocks)
    psd += double(X_block.Height()) * X_block.Width();
  for(size_t index = 0; index < block_info.block_indices.size(); ++index)
    {
      const size_t block = block_info.block_indices[index];
      for(const size_t parity : {0, 1})
        pairings += std::pow(double(pairing_sizes.at(2 * block + parity)), 2);
      const double S_block
        = std::pow(double(block_info.get_schur_block_size(block)), 2);
      S += S_block;
      largest_S = std::max(largest_S, S_block);
      B += sdp.free_var_matrix.blocks[index].AllocatedMemory();
    }

  // The residues of a matrix take about three times its own memory
  constexpr double residues = 3;
  const double all_stages = 2 * psd + 2 * residues * psd // L, L^{-1} for X
                            + 2 * psd                    // and for Y
                            + 2 * pairings               // A_X_inv, A_Y
                            + S                          // S or its factor
                            + B;                         // L^{-1} B

  const double element_bytes = (1 + solver.y.num_words()) * sizeof(mp_limb_t);
  // At least the largest block of S, and what all threads need to multiply it
  // with B
  const double factor_S
    = cholesky_memory_ratio * largest_S
      + double(env.num_threads())
          * estimate_bytes_to_solve(std::sqrt(largest_S), element_bytes)
          / element_bytes;
  // Residues of L^{-1} B, and this process's share of Q: the residues of one
  // half, and the numbers
  const double N = sdp.dual_objective_b.Height();
  const double compute_Q = B + (residues / 2 + 1) * N * N / mpi::Size();
  // This process's share of Q, and matrices as large as X in the centrality
  // correction: (dX, dY) before and after it, and the correction
  const double correct_direction = N * N / mpi::Size() + 5 * psd;

  return get_allocated_bytes(sdp) + get_allocated_bytes(solver)
         + size_t(element_bytes
                  * (all_stages
                     + std::max({factor_S, compute_Q, correct_direction})));
}

// Reserve one fifth of the total for allocator rounding, communication
// and scratch in both solvers. The matrices take the other four fifths.
constexpr size_t memory_reserve_denominator = 5;
constexpr long double with_memory_reserve(const long double matrix_bytes)
{
  return matrix_bytes * memory_reserve_denominator
         / (memory_reserve_denominator - 1);
}

// Prints the estimate for the node that needs most, and warns if it is above
// --maxMemory.
// Collective.
inline void print_memory_estimate(const Environment &env,
                                  const Solver_Parameters &parameters,
                                  const size_t process_bytes)
{
  const size_t node_bytes
    = mpi::AllReduce(process_bytes, mpi::SUM, env.comm_shared_mem);
  const size_t bytes = size_t(with_memory_reserve(
    mpi::AllReduce(node_bytes, mpi::MAX, mpi::COMM_WORLD)));
  if(mpi::Rank() != 0)
    return;
  Output("Estimated memory needed per node: ", pretty_print_bytes(bytes),
         ", --maxMemory: ", parameters.max_memory);
  if(bytes > parameters.max_memory.limit_or_infinite())
    SDPB_PRINT_WARNING("SDPB may need more than --maxMemory. The solve will "
                       "continue. If it runs out of memory, use more nodes.");
}
}

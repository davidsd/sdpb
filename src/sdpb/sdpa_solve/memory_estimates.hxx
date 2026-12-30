#pragma once

#include "SDP_Solver.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"

namespace Sdpb
{
inline size_t get_heap_allocated_bytes(const Sparse_Entry &entry)
{
  return get_heap_allocated_bytes(entry.value);
}
}
namespace Sdpb::Sdpa
{
using Sdpb::get_heap_allocated_bytes;

inline size_t get_heap_allocated_bytes(const SDP &sdp)
{
  return get_heap_allocated_bytes(sdp.sdp_blocks_F)
         + (sdp.shared_block_F ? get_heap_allocated_bytes(*sdp.shared_block_F)
                               : 0)
         + get_heap_allocated_bytes(sdp.sdp_block_F_0)
         + get_heap_allocated_bytes(sdp.primal_objective_c)
         + get_heap_allocated_bytes(sdp.objective_const);
}
inline size_t get_heap_allocated_bytes(const SDP_Solver &solver)
{
  return get_heap_allocated_bytes(solver.x)
         + get_heap_allocated_bytes(solver.X)
         + get_heap_allocated_bytes(solver.Y)
         + get_heap_allocated_bytes(solver.primal_residues)
         + get_heap_allocated_bytes(solver.dual_residues)
         + get_heap_allocated_bytes(solver.primal_objective)
         + get_heap_allocated_bytes(solver.dual_objective)
         + get_heap_allocated_bytes(solver.primal_error)
         + get_heap_allocated_bytes(solver.dual_error)
         + get_heap_allocated_bytes(solver.R_error)
         + get_heap_allocated_bytes(solver.duality_gap);
}

inline size_t
memory_per_process(const Environment &env, const Solver_Parameters &parameters)
{
  const size_t limit = parameters.max_memory.limit_or_infinite();
  // A system without /proc/meminfo reports zero for unknown memory.
  const size_t available = env.initial_node_mem_available();
  return (available ? std::min(available, limit) : limit)
         / mpi::Size(env.comm_shared_mem);
}

// The local columns of S are temporary storage. Give them at most the
// fifth reserved for scratch, apart from the minimum of one tile column.
// The distributed factor, block data and trace products must still fit.
inline int64_t
trace_columns_per_range(const Environment &env,
                        const Solver_Parameters &parameters, const Matrix &x)
{
  const size_t budget = memory_per_process(env, parameters);
  const size_t column
    = sizeof(mp_limb_t) * (1 + x.num_words()) * size_t(x.Height());
  return std::clamp<size_t>(budget / memory_reserve_denominator / column, 1,
                            x.Height());
}

// For the warning only. Allow for the factors and directions of every
// block, but only one block's trace products and nonzero residues at a time.
// Helpers keep a copy of the block on which they work.
inline size_t
estimate_trace_bytes(const Environment &env, const Block_Info &info,
                     const SDP &sdp, const SDP_Solver &solver,
                     const int64_t columns)
{
  const double bytes = 8 * (1 + solver.x.num_words());
  const double m = solver.x.Height();
  double total = 0, scratch = 0;
  const auto count
    = [&](size_t index, const std::vector<Constraint_Matrix> &F) {
        const double n = info.block_dimensions.at(index);
        total += n * n;
        size_t nonzeros = 0;
        for(const auto &matrix : F)
          nonzeros += matrix.size();
        // The groups keep U and its residues only at upper positions
        // used by some constraint. Each thread also forms one full U.
        const double positions = std::min(n * (n + 1) / 2, double(nonzeros));
        const double threads = env.num_threads();
        scratch = std::max(scratch, 4 * (2 * threads + 32) * positions
                                      + threads * n * n + 3 * nonzeros);
      };
  for(size_t b = 0; b < sdp.sdp_blocks_F.size(); ++b)
    count(info.block_indices.at(b), sdp.sdp_blocks_F.at(b));
  if(sdp.shared_block_F)
    count(info.shared_block->index, *sdp.shared_block_F);
  // Local columns at the requested width and this share of the distributed
  // upper triangle in residues and its factor.
  const double schur = m * columns + 2 * m * m / mpi::Size();
  return get_allocated_bytes(sdp) + get_allocated_bytes(solver)
         + size_t(bytes * (16 * total + scratch + schur));
}

// Estimate peak storage per process. Reserve one fifth for allocator
// rounding, communication and scratch. solve() sets the separate limit
// on pages kept for reuse.
inline Q_Cholesky::P_Memory_Limits
choose_P_memory_limits(const Environment &env,
                       const Solver_Parameters &parameters, const SDP &sdp,
                       const SDP_Solver &solver)
{
  const size_t budget = memory_per_process(env, parameters);
  const size_t usable = budget - budget / memory_reserve_denominator;
  const long double bytes = 8 * (1 + solver.x.num_words());
  const long double m = solver.x.Height();
  long double largest = 0, total = 0;
  for(const auto &X : solver.X.blocks)
    {
      const long double n = X.Height();
      total += n * n;
      largest = std::max(largest, n * n);
    }
  const long double stored
    = get_allocated_bytes(sdp) + get_allocated_bytes(solver);
  // Factors, inverses and directions, then one transformation per thread.
  // Allow four matrix equivalents for S, its residues and factor tiles.
  const long double fixed
    = stored
      + bytes * (16 * total + 4 * largest * env.num_threads() + 4 * m * m)
      + 16 * m * solver.X.blocks.size();
  // Up to two ranges, each with one ordinary and one residue matrix.
  // A residue matrix needs about 2*bits/23 primes of four bytes each.
  const long double per_column = 3 * largest * bytes;
  const long double capacity = fixed >= usable ? 0
                               : largest       ? (usable - fixed) / per_column
                                               : m;
  const int64_t width
    = capacity >= m ? int64_t(m) : int64_t(std::max(0.L, capacity / 2));
  const int64_t common = mpi::AllReduce(int(width), mpi::MIN, mpi::COMM_WORLD);
  if(common == 0)
    {
      // Two ranges of one column each, on the process that needs most
      const long double least = fixed + std::min(m, 2.L) * per_column;
      const size_t node_bytes = mpi::AllReduce(
        size_t(with_memory_reserve(least) * mpi::Size(env.comm_shared_mem)),
        mpi::MAX, mpi::COMM_WORLD);
      SDPB_RUNTIME_ERROR(
        "Too little memory to form the Schur complement. --maxMemory is ",
        parameters.max_memory, ", and --maxMemory=", (node_bytes >> 20) + 1,
        "M would do. If a node has less than that, use more nodes.");
    }
  // Blocks are only kept if a range has all columns on every process. Then
  // capacity >= m here too.
  const long double left = usable - fixed - per_column * m;
  return {common, common == m && left > 0 ? size_t(left) : 0};
}
}

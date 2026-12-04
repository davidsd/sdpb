#pragma once

#include "bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"
#include "sdp_solve/Block_Info.hxx"
#include "sdp_solve/SDP.hxx"
#include "sdp_solve/Solver_Parameters/Memory_Limit.hxx"
#include "sdpb_util/ostream/pretty_print_bytes.hxx"

#include <algorithm>
#include <vector>

// Split factors of the shared memory windows for Q = P^T P on this node,
// given the heights of the node's groups of blocks (P' for each group) and
// N = block_width. Called on all ranks (it reduces over COMM_WORLD).
// Separate from the overload below so that it can be unit-tested without
// an SDP (test/src/unit_tests/cases/get_syrk_Q_config.test.cxx).
inline Bigint_Syrk_Config
get_syrk_Q_config(const El::mpi::Comm &node_comm, const size_t num_nodes,
                  const std::vector<size_t> &blocks_height_per_group,
                  const size_t block_width, const Memory_Limit &max_memory,
                  const Memory_Limit &max_shared_memory,
                  const size_t other_memory, const bool batch_crt = false,
                  const bool residues_star_vr = false,
                  const size_t other_shmem = 0)
{
  // other_shmem: shared memory held by others while Q is computed (the
  // shared block solve's window); it is also part of other_memory
  const auto precision = El::gmp::Precision();
  const size_t max_group_height
    = blocks_height_per_group.empty()
        ? 0
        : *std::max_element(blocks_height_per_group.begin(),
                            blocks_height_per_group.end());

  const size_t max_total_mem = max_memory.limit_or_infinite();
  const size_t max_shared_mem = max_shared_memory.limit_or_infinite();

  const auto create_cfg
    = [&](const size_t input_split_factor, const size_t output_split_factor) {
        return Bigint_Syrk_Config(node_comm, precision, num_nodes,
                                  blocks_height_per_group, block_width,
                                  input_split_factor, output_split_factor,
                                  batch_crt, residues_star_vr);
      };

  const size_t max_input_split_factor = max_group_height;
  const size_t max_output_split_factor = block_width;

  const Bigint_Syrk_Config smallest_cfg
    = create_cfg(max_input_split_factor, max_output_split_factor);
  const Bigint_Syrk_Config largest_cfg = create_cfg(1, 1);

  const size_t min_total_bytes
    = smallest_cfg.node_total_bytes() + other_memory;
  const size_t min_shmem_bytes = smallest_cfg.node_shmem_bytes() + other_shmem;
  ASSERT(min_total_bytes <= max_total_mem,
         "Not enough memory: required at least ",
         pretty_print_bytes(min_total_bytes, true),
         " (compute_Q: ", pretty_print_bytes(smallest_cfg.node_total_bytes()),
         ", other: ", pretty_print_bytes(other_memory), ")",
         ", --maxMemory limit: ", max_memory);
  ASSERT(min_shmem_bytes <= max_shared_mem,
         "Not enough shared memory for compute_Q(): required at least ",
         pretty_print_bytes(min_shmem_bytes, true),
         ", --maxSharedMemory limit: ", max_shared_memory);

  // Find partition point of a range [begin, end) w.r.t predicate,
  // i.e. perform binary search to find p_0 such that:
  // f(p) == true for p in [begin; p_0)
  // f(p) == false for p in [p_0, end)
  // NB: fails if p_0 is out of range!
  // TODO deduplicate with sdpa_solve/SDP_Solver/run/step/Solver_Run_Config.cxx
  constexpr auto partition_point_unsafe
    = [](size_t begin, size_t end,
         const std::function<bool(const size_t &)> &predicate) -> size_t {
    ASSERT(begin != end);

    // Shortcut for the common case when we have enough memory for split_factor=1.
    if(!predicate(begin))
      return begin;

    // TODO: we don't need this case anymore, replace with ASSERT(begin < end)?
    const bool reverse = begin > end;
    if(reverse)
      std::swap(begin, end);

    std::vector<size_t> ps(end - begin);
    std::iota(ps.begin(), ps.end(), begin);
    if(reverse)
      std::reverse(ps.begin(), ps.end());

    const auto it = std::partition_point(ps.begin(), ps.end(), predicate);
    ASSERT(it != ps.end(), "Partition point not found!");
    return *it;
  };

  // Check if we have enough memory for given split factors.
  const auto enough_memory = [&max_memory, &max_shared_memory, &other_memory,
                              &other_shmem, &create_cfg](
                               const size_t input_split_factor,
                               const size_t output_split_factor) {
    const auto cfg = create_cfg(input_split_factor, output_split_factor);
    return cfg.node_total_bytes() + other_memory
             <= max_memory.limit_or_infinite()
           && cfg.node_shmem_bytes() + other_shmem
                <= max_shared_memory.limit_or_infinite();
  };

  size_t output_split_factor = partition_point_unsafe(
    1, max_output_split_factor + 1,
    [&enough_memory, &max_input_split_factor](const size_t split_factor) {
      return !enough_memory(max_input_split_factor, split_factor);
    });
  // All nodes must use the same output split factor (the output windows
  // are reduced window by window across nodes); nodes can differ in memory,
  // e.g. --qSolveRanks's copy of Q's factor is mostly on the first nodes.
  // As in the SDPA solver, take the largest, to avoid running out of memory.
  output_split_factor = El::mpi::AllReduce(output_split_factor, El::mpi::MAX,
                                           El::mpi::COMM_WORLD);

  // The smallest input split factor that fits the memory limits
  const size_t memory_input_split_factor = partition_point_unsafe(
    1, max_input_split_factor + 1,
    [&enough_memory, &output_split_factor](const size_t split_factor) {
      return !enough_memory(split_factor, output_split_factor);
    });

  // A one-pass 32-bit residue panel takes half the storage of the same
  // panel in BLAS doubles. Keep that input budget at the selected output
  // width, and take the fewest row passes that fit. Each rank group's
  // height is rounded up separately, so two passes need not suffice.
  const size_t input_budget
    = create_cfg(1, output_split_factor).input_windows_bytes() / 2;
  size_t lo = memory_input_split_factor, hi = max_input_split_factor;
  while(lo < hi)
    {
      const size_t mid = lo + (hi - lo) / 2;
      const auto c = create_cfg(mid, output_split_factor);
      if(c.input_windows_bytes() <= input_budget)
        hi = mid;
      else
        lo = mid + 1;
    }
  const size_t input_split_factor = lo;

  const auto cfg = create_cfg(input_split_factor, output_split_factor);

  // Print warnings for split factors that the memory limits force.
  if(node_comm.Rank() == 0)
    {
      const bool print_output_warning = cfg.output_split_factor > 1;
      const bool print_input_warning
        = memory_input_split_factor > 10;
      if(print_output_warning || print_input_warning)
        {
          std::ostringstream ss;
          El::BuildStream(ss, "rank=", El::mpi::Rank(),
                          ": BigInt_Shared_Memory_Syrk_Context:\n");
          if(print_output_warning)
            {
              El::BuildStream(ss, "\tOutput window is split by a factor of ",
                              cfg.output_split_factor,
                              ", which may affect performance.\n");
            }
          if(print_input_warning)
            {
              El::BuildStream(
                ss, "\tInput window is split by a large factor of ",
                cfg.input_split_factor, ", which may affect performance.\n");
            }
          El::BuildStream(
            ss,
            "\tConsider increasing available memory per node "
            "(--maxMemory and --maxSharedMemory options).",
            "\n\tTotal memory limit: ", max_memory,
            "\n\tShared memory limit: ", max_shared_memory,
            "\n\tOutput window:", "\n\t\tactual size after splitting: ",
            pretty_print_bytes(cfg.output_window_size() * sizeof(double),
                               true),
            "\n\t\toptimal size without splitting: ",
            pretty_print_bytes(
              largest_cfg.output_window_size() * sizeof(double), true),
            "\n\tInput window:"
            "\n\t\tactual size after splitting: ",
            pretty_print_bytes(cfg.input_windows_bytes(), true),
            "\n\t\tsize in one pass: ",
            pretty_print_bytes(largest_cfg.input_windows_bytes(), true));
          PRINT_WARNING(ss.str());
        }
    }
  return cfg;
}

inline Bigint_Syrk_Config
get_syrk_Q_config(const Block_Info &block_info, const SDP &sdp,
                  const Memory_Limit &max_memory,
                  const Memory_Limit &max_shared_memory,
                  const size_t other_memory, const bool batch_crt = false,
                  const bool residues_star_vr = false,
                  const size_t other_shmem = 0)
{
  const auto block_width = sdp.dual_objective_b.Height(); // = N

  std::vector<size_t> blocks_height_per_group;
  for(const auto &group :
      block_info.block_mapping.mapping.at(block_info.node_index))
    {
      size_t height = 0;
      for(const auto &block_index : group.block_indices)
        {
          // P' = height of the current block of sdp.free_var_matrix (aka B)
          height += block_info.get_schur_block_size(block_index);
        }
      blocks_height_per_group.push_back(height);
    }

  return get_syrk_Q_config(block_info.node_comm, block_info.num_nodes(),
                           blocks_height_per_group, block_width, max_memory,
                           max_shared_memory, other_memory, batch_crt,
                           residues_star_vr, other_shmem);
}

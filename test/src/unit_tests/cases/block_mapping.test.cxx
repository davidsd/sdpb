#include <catch2/catch_amalgamated.hpp>

#include "sdpb_util/block_mapping/compute_block_grid_mapping.hxx"
#include "test_util/diff.hxx"
#include "unit_tests/util/util.hxx"

#include <algorithm>
#include <unordered_set>

using Test_Util::REQUIRE_Equal::diff;

void diff(const Block_Map &a, const Block_Map &b)
{
  DIFF(a.num_procs, b.num_procs);
  DIFF(a.cost, b.cost);
  DIFF(a.block_indices, b.block_indices);
}

TEST_CASE("compute_block_grid_mapping")
{
  if(El::mpi::Rank() != 0)
    return;

  SECTION("Simple unsorted costs")
  {
    // This simple test failed because
    // compute_block_grid_mapping() did not sort block costs.
    // TODO: add more tests
    const size_t procs_per_node = 3;
    const size_t num_nodes = 1;
    std::vector<Block_Cost> block_costs = {{1, 0}, {2, 1}};
    auto mapping
      = compute_block_grid_mapping(procs_per_node, num_nodes, block_costs);

    // TODO in principle, order of Block_Map's in expected result is not fixed.
    // Here we choose the one that is generated
    // by current compute_block_grid_mapping() implementation.
    const decltype(mapping) expected_mapping
      = {{Block_Map(2, 2, {1}), Block_Map(1, 1, {0})}};
    DIFF(mapping, expected_mapping);

    {
      std::sort(block_costs.rbegin(), block_costs.rend());
      mapping
        = compute_block_grid_mapping(procs_per_node, num_nodes, block_costs);
      DIFF(mapping, expected_mapping);
    }
  }

  SECTION("Random")
  {
    size_t num_nodes = GENERATE(1, 2, 5);
    size_t procs_per_node = GENERATE(1, 10, 101);
    size_t num_blocks = GENERATE(1, 2, 30, 1001);

    CAPTURE(num_nodes);
    CAPTURE(procs_per_node);
    CAPTURE(num_blocks);

    std::vector<Block_Cost> block_costs;
    {
      INFO("Generate block_costs");
      block_costs.reserve(num_blocks);
      std::default_random_engine rand_engine;
      std::uniform_int_distribution<size_t> dist(0, num_blocks * 2);
      for(size_t index = 0; index < num_blocks; ++index)
        {
          size_t cost = dist(rand_engine);
          block_costs.emplace_back(cost, index);
        }
    }

    const auto old_mapping
      = compute_block_grid_mapping(procs_per_node, num_nodes, block_costs);
    const auto balanced = compute_balanced_block_grid_mapping(
      procs_per_node, num_nodes, block_costs);
    {
      INFO("the balanced mapping is never worse than the old one by "
           "its own costs");
      REQUIRE(max_cost_per_proc(balanced)
              <= max_cost_per_proc(old_mapping));
    }
    for(const auto *candidate : {&old_mapping, &balanced})
    {
      const auto &mapping = *candidate;
      INFO("Sanity checks for compute_block_grid_mapping() and "
           "compute_balanced_block_grid_mapping() results");
      CAPTURE(candidate == &balanced);
      // TODO add also checks for

      std::unordered_set<size_t> processed_indices;

      REQUIRE(mapping.size() == num_nodes);
      for(const auto &node_mapping : mapping)
        {
          size_t num_procs = 0;
          for(const auto &block_map : node_mapping)
            {
              REQUIRE(block_map.num_procs > 0);

              // Since each block is assigned to a single node,
              // there can be empty nodes if we don't have enough blocks.
              // Otherwise, each process should get some block.
              if(num_blocks >= num_nodes)
                REQUIRE(!block_map.block_indices.empty());

              size_t cost = 0;
              for(auto index : block_map.block_indices)
                {
                  CAPTURE(index);
                  REQUIRE(index < block_costs.size());
                  auto [it, inserted_for_a_first_time]
                    = processed_indices.insert(index);
                  REQUIRE(inserted_for_a_first_time);

                  cost += block_costs.at(index).cost;
                }
              REQUIRE(cost == block_map.cost);

              num_procs += block_map.num_procs;
            }
          INFO(
            "Mapping should contain procs_per_node processes for each node:");
          REQUIRE(num_procs == procs_per_node);
        }

      INFO("Check that all indices were added to mapping:");
      REQUIRE(processed_indices.size() == num_blocks);
    }
  }
}

TEST_CASE("compute_balanced_block_grid_mapping")
{
  if(El::mpi::Rank() != 0)
    return;
  INFO("a large Ising SDP (301 blocks, N = 5458) with the size map's "
       "costs on one node of 128 ranks. The old mapping gives "
       "each of the 36 largest blocks floor(1.96) = 1 rank, then a second "
       "to only 34 of them: the two left carry about twice the mean cost "
       "per rank (rows 66.7 s against 55.6 s with the measured map). "
       "The balanced one stays within 20% of the mean.");
  // (dim, num_points) classes and their size-map costs s N (N + 2 s) / 1000
  const std::vector<std::pair<size_t, size_t>> classes{
    {1, 29800},     {115, 2170100},  {147, 6840467},
    {1, 14671431},  {1, 26653488},   {36, 44107298}};
  std::vector<Block_Cost> costs;
  for(const auto &[count, cost] : classes)
    for(size_t k = 0; k < count; ++k)
      costs.emplace_back(cost, costs.size());
  REQUIRE(costs.size() == 301);
  double total = 0;
  for(const auto &c : costs)
    total += c.cost;
  const double mean = total / 128;
  const auto old_mapping = compute_block_grid_mapping(128, 1, costs);
  const auto balanced = compute_balanced_block_grid_mapping(128, 1, costs);
  CAPTURE(max_cost_per_proc(old_mapping) / mean);
  CAPTURE(max_cost_per_proc(balanced) / mean);
  REQUIRE(max_cost_per_proc(old_mapping) > 1.8 * mean);
  REQUIRE(max_cost_per_proc(balanced) < 1.2 * mean);
  size_t procs = 0, blocks = 0;
  for(const auto &m : balanced.at(0))
    {
      REQUIRE(m.num_procs > 0);
      REQUIRE(!m.block_indices.empty());
      REQUIRE((m.num_procs == 1 || m.block_indices.size() == 1));
      procs += m.num_procs;
      blocks += m.block_indices.size();
    }
  REQUIRE(procs == 128);
  REQUIRE(blocks == 301);
  INFO("A layout the old mapping already balances is kept as it is");
  const std::vector<Block_Cost> even{{5, 0}, {5, 1}, {5, 2}, {5, 3}};
  DIFF(compute_balanced_block_grid_mapping(2, 2, even),
       compute_block_grid_mapping(2, 2, even));
}

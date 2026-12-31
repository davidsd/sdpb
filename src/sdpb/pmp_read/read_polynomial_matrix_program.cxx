#include "pmp_read.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Group_Wrapper.hxx"
#include "sdpb/sdpb_util/block_mapping/compute_block_grid_mapping.hxx"
#include "sdpb/sdpb_util/block_mapping/create_mpi_block_mapping_groups.hxx"

#include <algorithm>
#include <limits>
#include <numeric>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
struct Mapping
{
  MPI_Comm_Wrapper mpi_comm;
  MPI_Group_Wrapper mpi_group;
  std::vector<size_t> source_indices;

  // costs[i]: the cost of source i
  Mapping(const Environment &env, const std::vector<size_t> &costs)
  {
    const size_t num_sources = costs.size();

    // Distribute sources among processes according to their costs.
    std::vector<Block_Cost> source_costs;
    source_costs.reserve(num_sources);
    for(size_t i = 0; i < num_sources; ++i)
      {
        source_costs.emplace_back(costs.at(i), i);
      }

    const auto node_comm = env.comm_shared_mem;
    SDPB_ASSERT_EQUAL(node_comm.Size() * env.num_nodes(), El::mpi::Size(),
                 SDPB_DEBUG_STRING(node_comm.Size()),
                 SDPB_DEBUG_STRING(env.num_nodes()),
                 "Each node should have the same number of processes.");
    // Reading a source (e.g. a file) from different nodes may be slower,
    // so we distribute sources across nodes and processes
    // in such a way that each source is assigned to a single node.
    // NB: in case of a single source, only first node will process it.
    // It can be slower than reading it from all ranks.
    // However, reading the same file from too many ranks looks non-optimal too.
    // In that case user should split input to several files.
    const auto mapping = compute_block_grid_mapping(
      node_comm.Size(), env.num_nodes(), source_costs);
    SDPB_ASSERT_EQUAL(mapping.size(), env.num_nodes());

    create_mpi_block_mapping_groups(mapping, node_comm, env.node_index(),
                                    mpi_group.value, mpi_comm.value,
                                    source_indices);
  }
};

// The cost of each source. Rank r asks sources r, r + size, ...
// (a cost may take a file system access or more), and all ranks get all.
std::vector<size_t>
compute_costs(const std::vector<std::unique_ptr<PMP_Source>> &sources)
{
  const size_t num_sources = sources.size();
  std::vector<size_t> costs(num_sources, 0);
  const size_t rank = El::mpi::Rank();
  const size_t size = El::mpi::Size();
  for(size_t i = rank; i < num_sources; i += size)
    {
      try
        {
          costs.at(i) = sources.at(i)->cost();
        }
      catch(std::exception &e)
        {
          SDPB_RUNTIME_ERROR("Error when computing the cost of ",
                             fs::path(sources.at(i)->name()), ": ", e.what());
        }
    }
  if(num_sources > 0)
    El::mpi::AllReduce(costs.data(), num_sources, El::mpi::SUM,
                       El::mpi::COMM_WORLD);

  // compute_block_grid_mapping() multiplies costs by the number of ranks.
  // If that overflows, it may give a source no ranks, and its blocks would
  // be lost.
  const size_t max_total = std::numeric_limits<size_t>::max() / size;
  size_t total = 0;
  for(const size_t cost : costs)
    {
      // Block_Cost counts 0 as 1
      const size_t block_cost = std::max<size_t>(cost, 1);
      SDPB_ASSERT(block_cost <= max_total - total,
                  "The costs of the sources are too large: their sum, times "
                  "the number of ranks, must fit in size_t");
      total += block_cost;
    }
  return costs;
}

// The checks that involve the whole group: they fail on all its ranks
// together. The block owners depend on each source's number of blocks, so
// all ranks of the group must get the same one.
void validate_group(const PMP_Read_Result &result, const El::mpi::Comm &comm)
{
  const size_t min_num_blocks
    = El::mpi::AllReduce(result.num_blocks, El::mpi::MIN, comm);
  const size_t max_num_blocks
    = El::mpi::AllReduce(result.num_blocks, El::mpi::MAX, comm);
  SDPB_ASSERT(min_num_blocks == max_num_blocks,
              "the ranks of the group got different numbers of blocks, "
              "from ",
              min_num_blocks, " to ", max_num_blocks);

  const int has_vectors
    = result.objective.has_value() || result.normalization.has_value();
  SDPB_ASSERT(El::mpi::AllReduce(has_vectors, El::mpi::MAX, comm) != 0
                || result.num_blocks > 0,
              "Nothing was read from the input.");
}

// Checks what a source returned on this rank: exactly the blocks this rank
// owns.
void validate(const PMP_Read_Result &result, const El::mpi::Comm &comm)
{
  SDPB_ASSERT(result.blocks.size() <= result.num_blocks,
              SDPB_DEBUG_STRING(result.blocks.size()),
              SDPB_DEBUG_STRING(result.num_blocks));

  for(auto &[index, block] : result.blocks)
    {
      SDPB_ASSERT(index < result.num_blocks, SDPB_DEBUG_STRING(index),
                  SDPB_DEBUG_STRING(result.num_blocks));
      SDPB_ASSERT(PMP_Source::owns(comm, index), "block ", index,
                  " belongs to rank ", PMP_Source::owner(comm, index),
                  " of the group, not to rank ", comm.Rank());
    }
  for(size_t index = 0; index < result.num_blocks; ++index)
    {
      SDPB_ASSERT(
        !PMP_Source::owns(comm, index) || result.blocks.count(index) != 0,
        "block ", index, " of ", result.num_blocks, " belongs to rank ",
        comm.Rank(), " of the group, but is missing there");
    }
}

// The lower of two limits, where a negative one means no limit
int64_t min_num_poles(const int64_t a, const int64_t b)
{
  if(a < 0 || b < 0)
    return std::max(a, b);
  return std::min(a, b);
}

// Samples the blocks and leaves result.blocks empty
std::map<size_t, Polynomial_Vector_Matrix>
make_matrices(PMP_Read_Result &result, const int64_t max_num_poles)
{
  std::map<size_t, Polynomial_Vector_Matrix> matrices;
  while(!result.blocks.empty())
    {
      // Free each block's memory before making the next matrix
      const auto node = result.blocks.extract(result.blocks.begin());
      const size_t index = node.key();
      const PMP_Block &block = node.mapped();
      try
        {
          SDPB_ASSERT(block.polynomials.Height() > 0, "no polynomials");
          const auto matrix = matrices.emplace(
            index,
            Polynomial_Vector_Matrix(
              block.polynomials, block.prefactor, block.reduced_prefactor,
              min_num_poles(block.max_num_poles.value_or(-1), max_num_poles),
              block.sample_points, block.sample_scalings,
              block.reduced_sample_scalings, block.bilinear_basis));
          SDPB_ASSERT(block.label.find('\0') == std::string::npos,
                      "a null character in the matrix's label after \"",
                      block.label.c_str(), "\"");
          matrix.first->second.label = block.label;
        }
      catch(std::exception &e)
        {
          SDPB_RUNTIME_ERROR("block ", index, ": ", e.what());
        }
    }
  return matrices;
}

// Check that vec.value() is the same for all ranks where vec.has_value()
// and broadcast it to other ranks.
template <class T>
[[nodiscard]] std::optional<std::vector<T>> check_and_broadcast_vector(
  const std::optional<std::vector<T>> &vec,
  // Parameters for debug output:
  const std::string &vector_name, const std::optional<size_t> &source_index,
  const std::vector<std::filesystem::path> &source_names,
  const El::mpi::Comm &comm = El::mpi::COMM_WORLD)
{
  if(comm.Size() == 1)
    return vec;

  // Choose the first rank that has data
  int root = vec.has_value() ? comm.Rank() : comm.Size();
  root = El::mpi::AllReduce(root, El::mpi::MIN, comm);

  // vector is missing on all ranks
  if(root == comm.Size())
    return vec;

  std::vector<T> result = vec.value_or(std::vector<T>{});
  // broadcast vector
  {
    size_t size = result.size();
    El::mpi::Broadcast(size, root, comm);

    result.resize(size);
    El::mpi::Broadcast(result.data(), size, root, comm);
  }

  // Check that all non-empty vectors were the same
  {
    size_t root_source_index = source_index.value_or(source_names.size());
    El::mpi::Broadcast(root_source_index, root, comm);

    if(vec.has_value())
      {
        SDPB_ASSERT(result == vec.value(), "Found different ", vector_name,
                    " vectors in the input:\n\t",
                    source_names.at(source_index.value()), "\n\t",
                    source_names.at(root_source_index));
      }
  }
  return result;
}
}

Polynomial_Matrix_Program
read_polynomial_matrix_program(const Environment &env,
                               const fs::path &input_file,
                               const int64_t max_num_poles,
                               const Verbosity &verbosity, Timers &timers)
{
  return read_polynomial_matrix_program(env, std::vector{input_file},
                                        max_num_poles, verbosity, timers);
}

Polynomial_Matrix_Program
read_polynomial_matrix_program(const Environment &env,
                               const std::vector<fs::path> &input_files,
                               const int64_t max_num_poles,
                               const Verbosity &verbosity, Timers &timers)
{
  return read_polynomial_matrix_program(env,
                                        pmp_sources_from_files(input_files),
                                        max_num_poles, verbosity, timers);
}

// Read a Polynomial Matrix Program from its sources.
//
// Reading is parallelized as follows:
// 1. Sources are distributed among (groups of) processes by their costs
//    via compute_block_grid_mapping().
// 2. A group of several processes reads a single source, whose matrices are
//    distributed among them in a round-robin way (PMP_Source::owner).
//    A single process may read several sources.
//    Each process keeps its matrices; a file source skips the rest.
// TODO: since IO is often a bottleneck, we can reduce it:
//   root of each group copies file content to a shared memory window,
//   and other processes read it.
Polynomial_Matrix_Program read_polynomial_matrix_program(
  const Environment &env,
  const std::vector<std::unique_ptr<PMP_Source>> &sources,
  const int64_t max_num_poles, const Verbosity &verbosity, Timers &timers)
{
  Scoped_Timer timer(timers, "read_pmp");

  std::optional<std::vector<El::BigFloat>> objective;
  std::optional<std::vector<El::BigFloat>> normalization;
  // Total number of PVM matrices
  size_t num_matrices = 0;
  // In case of several processes,
  // each process owns only some matrices.
  std::vector<Polynomial_Vector_Matrix> matrices;
  // global index of matrices[i], lies in [0..num_matrices)
  std::vector<size_t> matrix_index_local_to_global;
  // source name (e.g. input path) for each of the matrices
  std::vector<std::filesystem::path> block_paths;

  SDPB_ASSERT(!sources.empty(), "The input has no files or other sources");

  // Each source's name, as a path (pmp_info.json, messages)
  std::vector<fs::path> source_names;
  source_names.reserve(sources.size());
  for(const auto &source : sources)
    {
      SDPB_ASSERT(source != nullptr, "null PMP_Source");
      const auto name = source->name();
      SDPB_ASSERT(!name.empty(), "PMP_Source ", source_names.size(),
                  " has an empty name");
      source_names.push_back(name);
    }
  const size_t num_sources = source_names.size();

  // Read sources

  std::map<size_t, PMP_Read_Result> read_results;
  // The matrices of each source that this rank owns, by index in the source
  std::map<size_t, std::map<size_t, Polynomial_Vector_Matrix>> source_matrices;
  {
    Scoped_Timer parse_timer(timers, "parse");
    // Determine which processes will read which sources
    const Mapping mapping(env, compute_costs(sources));
    for(const auto source_index : mapping.source_indices)
      {
        const auto &source_name = source_names.at(source_index);
        Scoped_Timer read_source_timer(
          timers, "file_" + std::to_string(source_index) + "="
                    + source_name.filename().string());
        if(verbosity >= Verbosity::trace)
          {
            El::Output("rank=", El::mpi::Rank(), " read ", source_name);
          }

        const El::mpi::Comm comm(mapping.mpi_comm.value.comm);

        PMP_Read_Result read_result;
        try
          {
            read_result = sources.at(source_index)->read(comm);
            // First the checks that fail on all ranks of the group together
            validate_group(read_result, comm);
            validate(read_result, comm);
            source_matrices.emplace(source_index,
                                    make_matrices(read_result, max_num_poles));
          }
        catch(std::exception &e)
          {
            SDPB_RUNTIME_ERROR("Error when reading ", source_name, ": ",
                               e.what());
          }

        {
          auto [it, inserted]
            = read_results.insert({source_index, std::move(read_result)});
          SDPB_ASSERT(inserted, "Duplicate parsing result for ",
                      source_names.at(source_index));
        }
      }
  }

  // Total number of matrices in previous sources.
  // Used to calculate matrix_index_local_to_global (= index_local + offset)
  std::vector<size_t> matrix_index_offset_per_source(num_sources, 0);

  // Synchronize number of matrices in each source
  {
    Scoped_Timer sync_num_matrices_timer(timers, "sync_num_matrices");

    std::vector<size_t> num_matrices_per_source(num_sources, 0);
    for(auto &[source_index, read_result] : read_results)
      {
        num_matrices_per_source.at(source_index) = read_result.num_blocks;
      }
    El::mpi::AllReduce(num_matrices_per_source.data(), num_sources,
                       El::mpi::MAX, El::mpi::COMM_WORLD);

    matrix_index_offset_per_source.at(0) = 0;
    for(size_t source_index = 1; source_index < num_sources; ++source_index)
      {
        matrix_index_offset_per_source.at(source_index)
          = matrix_index_offset_per_source.at(source_index - 1)
            + num_matrices_per_source.at(source_index - 1);
      }

    num_matrices
      = std::accumulate(num_matrices_per_source.begin(),
                        num_matrices_per_source.end(), static_cast<size_t>(0));
  }

  // Get objective, normalization and polynomial vector matrices
  // + calculate block indices
  // NB: after this loop, data it moved from read_results, don't use it!
  std::optional<size_t> objective_source_index;
  std::optional<size_t> normalization_source_index;
  for(auto &&[source_index, read_result] : read_results)
    {
      if(read_result.objective.has_value())
        {
          if(!objective.has_value())
            {
              objective = std::move(read_result.objective);
              objective_source_index = source_index;
            }
          else
            {
              SDPB_ASSERT(
                objective == read_result.objective,
                "Found different objective vectors in the input:\n\t",
                source_names.at(objective_source_index.value()), "\n\t",
                source_names.at(source_index));
            }
        }
      if(read_result.normalization.has_value())
        {
          if(!normalization.has_value())
            {
              normalization = std::move(read_result.normalization);
              normalization_source_index = source_index;
            }
          else
            {
              SDPB_ASSERT(
                normalization == read_result.normalization,
                "Found different normalization vectors in the input:\n\t",
                source_names.at(normalization_source_index.value()), "\n\t",
                source_names.at(source_index));
            }
        }
      for(auto &[index_in_source, matrix] : source_matrices.at(source_index))
        {
          size_t global_index = matrix_index_offset_per_source.at(source_index)
                                + index_in_source;
          matrices.emplace_back(std::move(matrix));
          matrix_index_local_to_global.push_back(global_index);
          block_paths.push_back(source_names.at(source_index));
        }
    }

  {
    Scoped_Timer sync_objective_timer(timers, "sync_objective_normalization");
    // TODO we can store objective on one rank, no need to synchronize it
    objective = check_and_broadcast_vector(
      objective, "objective", objective_source_index, source_names);
    normalization
      = check_and_broadcast_vector(normalization, "normalization",
                                   normalization_source_index, source_names);
  }

  SDPB_ASSERT(objective.has_value(), "objective not found in the input");
  for(size_t i = 0; i < matrices.size(); ++i)
    {
      const auto &polynomials = matrices.at(i).polynomials;
      for(size_t row = 0; row < polynomials.Height(); ++row)
        for(size_t col = 0; col < polynomials.Width(); ++col)
          SDPB_ASSERT_EQUAL(polynomials(row, col).size(), objective->size(),
                            "A vector of polynomials and the objective have "
                            "different lengths: ",
                            block_paths.at(i), ", block ",
                            matrix_index_local_to_global.at(i), " of the PMP");
    }

  return Polynomial_Matrix_Program(
    std::move(objective.value()), std::move(normalization), num_matrices,
    std::move(matrices), std::move(matrix_index_local_to_global),
    std::move(block_paths));
}
}

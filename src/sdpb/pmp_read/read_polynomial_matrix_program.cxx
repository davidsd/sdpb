#include "sdpb/sdpb_util/BuildString.hxx"
#include "PMP_Reader.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/Byte_Buffer.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/block_mapping/compute_block_grid_mapping.hxx"
#include "sdpb/sdpb_util/block_mapping/compute_one_rank_mapping.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Group_Wrapper.hxx"
#include "sdpb/sdpb_util/block_mapping/create_mpi_block_mapping_groups.hxx"

#include <algorithm>
#include <array>
#include <limits>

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

  // Distribute the sources with these costs (Block_Cost::index is the
  // source's index) among processes.
  Mapping(const Environment &env, const std::vector<Block_Cost> &source_costs)
  {
    const auto node_comm = env.comm_shared_mem;
    SDPB_ASSERT_EQUAL(node_comm.Size() * env.num_nodes(), mpi::Size(),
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
    const auto one_rank_mapping = compute_one_rank_mapping(
      node_comm.Size(), env.num_nodes(), source_costs);
    const auto mapping
      = one_rank_mapping.has_value()
          ? one_rank_mapping.value()
          : compute_block_grid_mapping(node_comm.Size(), env.num_nodes(),
                                       source_costs);
    SDPB_ASSERT_EQUAL(mapping.size(), env.num_nodes());

    create_mpi_block_mapping_groups(mapping, node_comm, env.node_index(),
                                    mpi_group.value, mpi_comm.value,
                                    source_indices);
  }
};

// The costs of the sources with these indices. Rank r asks indices r,
// r + size, ... (a cost may take a file system access or more), and all
// ranks get all.
std::vector<Block_Cost>
compute_costs(const std::vector<std::unique_ptr<PMP_Source>> &sources,
              const std::vector<size_t> &source_indices)
{
  const size_t num_sources = source_indices.size();
  std::vector<size_t> costs(num_sources, 0);
  const size_t rank = mpi::Rank();
  const size_t size = mpi::Size();
  for(size_t i = rank; i < num_sources; i += size)
    {
      const auto &source = *sources.at(source_indices.at(i));
      try
        {
          costs.at(i) = source.cost();
        }
      catch(std::exception &e)
        {
          SDPB_RUNTIME_ERROR("Error when computing the cost of ",
                             fs::path(source.name()), ": ", e.what());
        }
    }
  if(num_sources > 0)
    mpi::AllReduce(costs.data(), num_sources, mpi::SUM, mpi::COMM_WORLD);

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

  std::vector<Block_Cost> result;
  result.reserve(num_sources);
  for(size_t i = 0; i < num_sources; ++i)
    result.emplace_back(costs.at(i), source_indices.at(i));
  return result;
}

// The checks that involve the whole group: they fail on all its ranks
// together. The block owners depend on each source's number of blocks, so
// all ranks of the group must get the same one.
void validate_group(const PMP_Read_Result &result, const mpi::Comm &comm)
{
  const size_t min_num_blocks
    = mpi::AllReduce(result.num_blocks, mpi::MIN, comm);
  const size_t max_num_blocks
    = mpi::AllReduce(result.num_blocks, mpi::MAX, comm);
  SDPB_ASSERT(min_num_blocks == max_num_blocks,
              "the ranks of the group got different numbers of blocks, "
              "from ",
              min_num_blocks, " to ", max_num_blocks);

  const int has_vectors
    = result.objective.has_value() || result.normalization.has_value();
  SDPB_ASSERT(mpi::AllReduce(has_vectors, mpi::MAX, comm) != 0
                || result.num_blocks > 0,
              "Nothing was read from the input.");
}

// Checks what a source returned on this rank: exactly the blocks this rank
// owns.
void validate(const PMP_Read_Result &result, const mpi::Comm &comm)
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

// A source may have stored exact coefficients before the conversion
// raised the precision. Arithmetic with BigFloat keeps the precision of
// the left operand, so widen these numbers before any polynomial evaluation.
void use_conversion_precision(std::vector<BigFloat> &values)
{
  const auto bits = gmp::Precision();
  for(auto &x : values)
    if(x.Precision() < bits)
      x.gmp_float.set_prec(bits);
}

void use_conversion_precision(Polynomial_Vector &polynomials)
{
  for(auto &p : polynomials)
    use_conversion_precision(p.coefficients);
}

void use_conversion_precision(PMP_Read_Result &result)
{
  if(result.objective)
    use_conversion_precision(*result.objective);
  if(result.normalization)
    use_conversion_precision(*result.normalization);
  for(auto &[index, block] : result.blocks)
    {
      auto &p = block.polynomials;
      for(size_t j = 0; j < p.Width(); ++j)
        for(size_t i = 0; i < p.Height(); ++i)
          use_conversion_precision(p(i, j));
      if(block.sampled_values)
        {
          auto &v = *block.sampled_values;
          for(size_t j = 0; j < v.Width(); ++j)
            for(size_t i = 0; i < v.Height(); ++i)
              for(auto &values : v(i, j))
                use_conversion_precision(values);
        }
      if(block.sample_points)
        use_conversion_precision(*block.sample_points);
      if(block.sample_scalings)
        use_conversion_precision(*block.sample_scalings);
      if(block.reduced_sample_scalings)
        use_conversion_precision(*block.reduced_sample_scalings);
      if(block.bilinear_basis)
        for(auto &basis : *block.bilinear_basis)
          use_conversion_precision(basis);
      if(block.interval)
        {
          // Assignment would round back to the old endpoints' precision.
          auto ends = block.interval->endpoints();
          const auto basis = block.interval->polynomial_basis();
          block.interval.emplace(std::move(ends), basis);
        }
    }
}

Polynomial_Vector_Matrix
make_matrix(PMP_Block &&block, const int64_t max_num_poles)
{
  const int64_t num_poles
    = min_num_poles(block.max_num_poles.value_or(-1), max_num_poles);
  const bool is_sampled = block.sampled_values.has_value();
  SDPB_ASSERT(!is_sampled || block.polynomials.Height() == 0,
              "both polynomials and their sampled values are given");
  SDPB_ASSERT(is_sampled || block.polynomials.Height() > 0, "no polynomials");
  return is_sampled
           ? Polynomial_Vector_Matrix(
               std::move(block.sampled_values).value(), block.prefactor,
               block.reduced_prefactor, num_poles, block.sample_points,
               block.num_sample_points, block.sample_scalings,
               block.reduced_sample_scalings, block.bilinear_basis,
               block.interval)
           : Polynomial_Vector_Matrix(
               std::move(block.polynomials), block.prefactor,
               block.reduced_prefactor, num_poles, block.sample_points,
               block.sample_scalings, block.reduced_sample_scalings,
               block.bilinear_basis, block.interval);
}

// Check that vec.value() is the same for all ranks where vec.has_value()
// and broadcast it to other ranks.
template <class T>
[[nodiscard]] std::optional<std::vector<T>> check_and_broadcast_vector(
  const std::optional<std::vector<T>> &vec,
  // Parameters for debug output:
  const std::string &vector_name, const std::optional<size_t> &source_index,
  const std::vector<std::filesystem::path> &source_names,
  const mpi::Comm &comm = mpi::COMM_WORLD)
{
  if(comm.Size() == 1)
    return vec;

  // Choose the first rank that has data
  int root = vec.has_value() ? comm.Rank() : comm.Size();
  root = mpi::AllReduce(root, mpi::MIN, comm);

  // vector is missing on all ranks
  if(root == comm.Size())
    return vec;

  Byte_Writer writer;
  if(comm.Rank() == root)
    writer.put(vec.value());
  auto bytes = writer.bytes();
  size_t size = bytes.size();
  mpi::Broadcast(size, root, comm);
  bytes.resize(size);
  mpi::Broadcast(bytes.data(), size, root, comm);
  auto result = Byte_Reader(bytes).get<std::vector<T>>();

  // Check that all non-empty vectors were the same
  {
    size_t root_source_index = source_index.value_or(source_names.size());
    mpi::Broadcast(root_source_index, root, comm);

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

// A vector that several sources may give (the objective, the normalization):
// checks that all that give it give the same one, and returns it on every
// rank. Collective.
std::optional<std::vector<BigFloat>> synchronize_vector(
  const std::map<size_t, PMP_Read_Result> &results,
  std::optional<std::vector<BigFloat>> PMP_Read_Result::*const member,
  const std::string &vector_name, const std::vector<fs::path> &source_names)
{
  std::optional<std::vector<BigFloat>> vector;
  std::optional<size_t> vector_source_index;
  for(const auto &[source_index, result] : results)
    {
      const auto &source_vector = result.*member;
      if(!source_vector.has_value())
        continue;
      if(!vector.has_value())
        {
          vector = source_vector;
          vector_source_index = source_index;
        }
      SDPB_ASSERT(vector == source_vector, "Found different ", vector_name,
                  " vectors in the input:\n\t",
                  source_names.at(vector_source_index.value()), "\n\t",
                  source_names.at(source_index));
    }
  // TODO we can store objective on one rank, no need to synchronize it
  return check_and_broadcast_vector(vector, vector_name, vector_source_index,
                                    source_names);
}

// Whether some rank has read an objective, and some rank a normalization.
// Collective.
bool found_objective_and_normalization(
  const std::map<size_t, PMP_Read_Result> &results)
{
  std::array<int, 2> found{0, 0};
  for(const auto &[source_index, result] : results)
    {
      if(result.objective.has_value())
        found[0] = 1;
      if(result.normalization.has_value())
        found[1] = 1;
    }
  mpi::AllReduce(found.data(), found.size(), mpi::MAX, mpi::COMM_WORLD);
  return found[0] != 0 && found[1] != 0;
}

struct Source_Choice
{
  std::vector<size_t> wanted, unwanted;
};

// The sources to read, and those whose blocks the caller has already. Sets
// num_matrices_per_source for the latter.
Source_Choice choose_sources(
  const std::vector<fs::path> &source_names,
  const std::function<std::optional<size_t>(const std::string &source_name)>
    &num_blocks_if_reused,
  std::vector<size_t> &num_matrices_per_source)
{
  Source_Choice result;
  for(size_t source_index = 0; source_index < source_names.size();
      ++source_index)
    {
      std::optional<size_t> num_blocks;
      if(num_blocks_if_reused)
        num_blocks
          = num_blocks_if_reused(source_names.at(source_index).string());
      if(num_blocks.has_value())
        {
          num_matrices_per_source.at(source_index) = num_blocks.value();
          result.unwanted.push_back(source_index);
        }
      else
        {
          result.wanted.push_back(source_index);
        }
    }
  SDPB_ASSERT(!result.wanted.empty(),
              "No source is left to read: the blocks of all of them are "
              "reused.");
  return result;
}

}

PMP_Read_Result PMP_Reader::read(const size_t index, const mpi::Comm &comm)
{
  const fs::path path = sources.at(index)->name();
  Scoped_Timer timer(timers, "file_" + std::to_string(index) + "="
                               + path.filename().string());
  if(verbosity >= Verbosity::trace)
    Output("rank=", mpi::Rank(), " read ", path);
  try
    {
      auto result = sources.at(index)->read(comm);
      use_conversion_precision(result);
      validate_group(result, comm);
      validate(result, comm);
      return result;
    }
  catch(const std::exception &e)
    {
      SDPB_RUNTIME_ERROR("Error when reading ", path, ": ", e.what());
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
  auto pmp
    = read_polynomial_matrix_program(env, pmp_sources_from_files(input_files),
                                     max_num_poles, verbosity, timers);
  // Older file-based consumers evaluate the coefficient vectors directly.
  // With sampled data these vectors are placeholders for dimensions only.
  for(const auto &matrix : pmp.matrices)
    {
      SDPB_ASSERT(!matrix.interval, "Closed intervals require pmp2sdp");
      SDPB_ASSERT(!matrix.sampled_values,
                  "sampledValues require pmp2sdp. "
                  "For pmp2functions supply polynomial coefficients.");
    }
  return pmp;
}

Polynomial_Matrix_Program read_polynomial_matrix_program(
  const Environment &env,
  const std::vector<std::unique_ptr<PMP_Source>> &sources,
  const int64_t max_num_poles, const Verbosity &verbosity, Timers &timers,
  const std::function<std::optional<size_t>(const std::string &source_name)>
    &num_blocks_if_reused)
{
  PMP_Reader reader(env, sources, max_num_poles, verbosity, timers,
                    num_blocks_if_reused);
  reader.read_all();
  return std::move(reader.program);
}

PMP_Reader::PMP_Reader(
  const Environment &env,
  const std::vector<std::unique_ptr<PMP_Source>> &sources,
  const int64_t max_num_poles, const Verbosity verbosity, Timers &timers,
  const std::function<std::optional<size_t>(const std::string &)> &reused)
    : sources(sources),
      max_num_poles(max_num_poles),
      verbosity(verbosity),
      timers(timers),
      program(read_header(env, reused))
{}

Polynomial_Matrix_Program PMP_Reader::read_header(
  const Environment &env,
  const std::function<std::optional<size_t>(const std::string &)>
    &num_blocks_if_reused)
{
  Scoped_Timer timer(timers, "read_pmp");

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

  // The number of blocks of each source, 0 where it is not known yet
  std::vector<size_t> num_matrices_per_source(num_sources, 0);
  const auto chosen = choose_sources(source_names, num_blocks_if_reused,
                                     num_matrices_per_source);

  // Determine which processes will read which sources
  Mapping mapping(env, [&] {
    Scoped_Timer costs_timer(timers, "source_costs");
    return compute_costs(sources, chosen.wanted);
  }());
  const auto group_comm = mapping.mpi_comm.value;
  source_indices = std::move(mapping.source_indices);
  std::sort(source_indices.begin(), source_indices.end());
  {
    Scoped_Timer parse_timer(timers, "parse");
    for(const size_t index : source_indices)
      {
        auto count = sources.at(index)->num_blocks_if_known();
        // Reading is collective. A header seen by just one rank must
        // never change the order of reads within a group.
        int known = count.has_value();
        if(group_comm.Size() > 1)
          known = mpi::AllReduce(known, mpi::MIN, group_comm);
        if(!known)
          {
            auto result = read(index, group_comm);
            count = result.num_blocks;
            results.emplace(index, std::move(result));
          }
        num_matrices_per_source.at(index) = *count;
      }
  }

  // An unwanted source may be the one with the objective or the normalization
  if(!chosen.unwanted.empty() && !found_objective_and_normalization(results))
    {
      Scoped_Timer unwanted_timer(timers, "read_without_blocks");
      for(size_t i = mpi::Rank(); i < chosen.unwanted.size(); i += mpi::Size())
        {
          const size_t source_index = chosen.unwanted.at(i);
          if(const auto count
             = sources.at(source_index)->num_blocks_if_known())
            SDPB_ASSERT_EQUAL(*count, num_matrices_per_source.at(source_index),
                              "The number of blocks has changed in ",
                              source_names.at(source_index),
                              ". Use --replaceInput for this source.");
          else
            try
              {
                auto result = sources.at(source_index)->read_without_blocks();
                use_conversion_precision(result);
                SDPB_ASSERT_EQUAL(result.num_blocks,
                                  num_matrices_per_source.at(source_index),
                                  "The number of blocks has changed.");
                results.emplace(source_index, std::move(result));
              }
            catch(const std::exception &e)
              {
                SDPB_RUNTIME_ERROR("Error when reading ",
                                   source_names.at(source_index), ": ",
                                   e.what());
              }
        }
    }

  size_t num_matrices = 0;
  {
    Scoped_Timer sync_num_matrices_timer(timers, "sync_num_matrices");
    mpi::AllReduce(num_matrices_per_source.data(), num_sources, mpi::MAX,
                   mpi::COMM_WORLD);
    for(const auto count : num_matrices_per_source)
      {
        offsets.push_back(num_matrices);
        SDPB_ASSERT(count <= std::numeric_limits<size_t>::max() - num_matrices,
                    "Too many matrices in the input");
        num_matrices += count;
      }
  }

  std::optional<std::vector<BigFloat>> objective;
  std::optional<std::vector<BigFloat>> normalization;
  {
    Scoped_Timer sync_objective_timer(timers, "sync_objective_normalization");
    objective = synchronize_vector(results, &PMP_Read_Result::objective,
                                   "objective", source_names);
    normalization = synchronize_vector(
      results, &PMP_Read_Result::normalization, "normalization", source_names);
  }
  SDPB_ASSERT(objective.has_value(), "objective not found in the input");

  Polynomial_Matrix_Program pmp(
    std::move(*objective), std::move(normalization), num_matrices, {}, {}, {});
  for(const auto &[index, result] : results)
    if(result.objective || result.normalization)
      pmp.include_writer_precision(result.writer_precision);
  for(size_t i = 0; i < num_sources; ++i)
    pmp.sources.emplace_back(source_names.at(i),
                             num_matrices_per_source.at(i));

  // The source contract fixes the owners, even before the blocks arrive.
  // Reserve once because vector growth can copy every coefficient.
  size_t local = 0;
  for(const auto index : source_indices)
    for(size_t i = 0; i < num_matrices_per_source.at(index); ++i)
      {
        const int owner = PMP_Source::owner(group_comm, i);
        pmp.group_matrices.emplace_back(offsets.at(index) + i, owner);
        if(owner == group_comm.Rank())
          ++local;
      }
  pmp.matrices.reserve(local);
  pmp.group_comm = std::make_shared<MPI_Comm_Wrapper>();
  swap(*pmp.group_comm, mapping.mpi_comm);
  return pmp;
}

bool PMP_Reader::read_next()
{
  if(next == source_indices.size())
    return false;
  const auto index = source_indices.at(next++);
  const auto &[path, count] = program.sources.at(index);
  auto retained = results.extract(index);
  PMP_Read_Result result;
  if(!retained.empty())
    result = std::move(retained.mapped());
  else
    {
      Scoped_Timer parse_timer(timers, "parse_last_" + std::to_string(index));
      result = read(index, program.group_comm->value);
      SDPB_ASSERT(!result.objective && !result.normalization,
                  "Expected only matrices in ", path);
    }
  SDPB_ASSERT_EQUAL(result.num_blocks, count, "Block count changed in ", path);
  if(result.num_blocks)
    program.include_writer_precision(result.writer_precision);
  while(!result.blocks.empty())
    {
      auto node = result.blocks.extract(result.blocks.begin());
      const size_t global = offsets.at(index) + node.key();
      try
        {
          auto label = std::move(node.mapped().label);
          SDPB_ASSERT(label.find('\0') == std::string::npos,
                      "a null character in the matrix's label after \"",
                      label.c_str(), "\"");
          auto &matrix = program.matrices.emplace_back(
            make_matrix(std::move(node.mapped()), max_num_poles));
          matrix.label = std::move(label);
          const auto &p = matrix.polynomials;
          for(size_t row = 0; row < p.Height(); ++row)
            for(size_t col = 0; col < p.Width(); ++col)
              SDPB_ASSERT_EQUAL(
                p(row, col).size(), program.objective.size(),
                "A vector of polynomials and the objective have "
                "different lengths: ",
                path, ", block ", global, " of the PMP");
          program.matrix_index_local_to_global.push_back(global);
          program.block_paths.push_back(path);
        }
      catch(const std::exception &e)
        {
          SDPB_RUNTIME_ERROR("Error when reading ", path, ": block ",
                             node.key(), ": ", e.what());
        }
    }
  return true;
}

void PMP_Reader::read_all()
{
  while(read_next()) {}
}
}

#include "PMP_File_Parse_Result.hxx"
#include "pmp_read.hxx"
#include "sdp_solve/Block_Info.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/block_mapping/compute_block_grid_mapping.hxx"
#include "sdpb_util/block_mapping/create_mpi_block_mapping_groups.hxx"

#include <algorithm>
#include <limits>
#include <memory>

namespace fs = std::filesystem;

// An assembled part's share of the reading, for the distribution below
size_t assemble_input_cost(const std::filesystem::path &path);
bool is_part_binding(const std::filesystem::path &path);

namespace
{
  struct Mapping
  {
    MPI_Comm_Wrapper mpi_comm;
    MPI_Group_Wrapper mpi_group;
    std::vector<size_t> file_indices;

    // Only files with indices in files_to_parse are distributed, by costs[j] (file files_to_parse[j]; file_costs below).
    Mapping(const Environment &env, const std::vector<size_t> &files_to_parse,
            const std::vector<unsigned long long> &costs)
    {
      // Distribute files among processes according to file size.
      ASSERT_EQUAL(costs.size(), files_to_parse.size());
      std::vector<Block_Cost> file_costs;
      file_costs.reserve(files_to_parse.size());
      for(size_t j = 0; j < files_to_parse.size(); ++j)
        file_costs.emplace_back(costs[j], files_to_parse[j]);

      const auto node_comm = env.comm_shared_mem;
      ASSERT_EQUAL(node_comm.Size() * env.num_nodes(), El::mpi::Size(),
                   DEBUG_STRING(node_comm.Size()),
                   DEBUG_STRING(env.num_nodes()),
                   "Each node should have the same number of processes.");
      // Reading file from different nodes may be slower,
      // so we distribute files across nodes and processes
      // in such a way that each file is assigned to a single node.
      // NB: in case of a single input file, only first node will process it.
      // It can be slower than reading it from all ranks.
      // However, reading the same file from too many ranks looks non-optimal too.
      // In that case user should split input to several files.
      const auto mapping = compute_block_grid_mapping(
        node_comm.Size(), env.num_nodes(), file_costs);
      ASSERT_EQUAL(mapping.size(), env.num_nodes());

      create_mpi_block_mapping_groups(mapping, node_comm, env.node_index(),
                                      mpi_group.value, mpi_comm.value,
                                      file_indices);
    }
  };

  // The file list and the files' costs, each made once for all ranks. Before, every rank expanded the .nsv lists and
  // canonicalized all of call 1's 302 paths (each part in its own directory, 19 levels deep: ~9 ms a path on a Lustre client
  // that hasn't seen it, 2.7 s for the list), and opened the 300 .assemble files (now .bind3.json) and their plans to cost them. Now rank 0 reads
  // the .nsv lists and the ranks canonicalize (and cost) the files in slices, i % ranks, in parallel: the same paths and costs.
  std::string pack(const std::vector<std::string> &strings)
  {
    std::string packed;
    for(const auto &x : strings)
      {
        packed += x;
        packed.push_back('\0');
      }
    return packed;
  }
  std::vector<std::string> unpack(const std::string &packed)
  {
    std::vector<std::string> strings;
    for(size_t at = 0; at < packed.size();)
      {
        const size_t end = packed.find('\0', at);
        strings.emplace_back(packed.substr(at, end - at));
        at = end + 1;
      }
    return strings;
  }
  // The input files with every .nsv replaced by its content (recursively), as collect_files_expanding_nsv, not canonicalized
  void expand_nsv(const fs::path &file, std::vector<std::string> &out)
  {
    if(file.empty())
      return;
    if(file.extension() == ".nsv")
      for(const auto &inner : read_nsv_file_list(file))
        expand_nsv(inner, out);
    else
      out.push_back(file.string());
  }

  std::vector<fs::path> broadcast_file_list(const std::vector<fs::path> &input_files)
  {
    const int rank = El::mpi::Rank(), size = El::mpi::Size();
    std::string packed;
    if(rank == 0)
      {
        std::vector<std::string> raw;
        for(const auto &f : input_files)
          expand_nsv(f, raw);
        packed = pack(raw);
      }
    unsigned long long n = packed.size();
    MPI_Bcast(&n, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
    packed.resize(n);
    MPI_Bcast(packed.data(), int(n), MPI_CHAR, 0, MPI_COMM_WORLD);
    const auto raw = unpack(packed);

    // rank r canonicalizes files r, r + size, ...
    std::vector<std::string> mine;
    for(size_t i = rank; i < raw.size(); i += size)
      mine.push_back(weakly_canonical(fs::path(raw[i])).string());
    const std::string sent = pack(mine);
    const int count = sent.size();
    std::vector<int> counts(size), displs(size);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    size_t total = 0;
    for(int r = 0; r < size; ++r)
      {
        displs[r] = total;
        total += counts[r];
      }
    ASSERT(total < size_t(std::numeric_limits<int>::max()), "the input file list has ", total, " bytes");
    std::string all(total, '\0');
    MPI_Allgatherv(sent.data(), count, MPI_CHAR, all.data(), counts.data(),
                   displs.data(), MPI_CHAR, MPI_COMM_WORLD);
    std::vector<fs::path> files(raw.size());
    for(int r = 0; r < size; ++r)
      {
        const auto slice = unpack(all.substr(displs[r], counts[r]));
        for(size_t j = 0; j < slice.size(); ++j)
          files.at(r + j * size) = slice[j];
      }
    return files;
  }

  // The cost of each file to parse (by its index in files_to_parse): its size; an assembled part's file is a few lines, and
  // its work goes with its template part's size, as a JSON part's does (assemble_input_cost). Rank r costs files j % size == r.
  std::vector<unsigned long long>
  file_costs(const std::vector<fs::path> &files,
             const std::vector<size_t> &files_to_parse)
  {
    const size_t rank = El::mpi::Rank(), size = El::mpi::Size();
    std::vector<unsigned long long> costs(files_to_parse.size(), 0);
    for(size_t j = rank; j < files_to_parse.size(); j += size)
      {
        const auto &path = files.at(files_to_parse[j]);
        costs[j] = is_part_binding(path)
                     ? assemble_input_cost(path)
                     : fs::file_size(path);
      }
    MPI_Allreduce(MPI_IN_PLACE, costs.data(), int(costs.size()),
                  MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    return costs;
  }

  // Check that vec.value() is the same for all ranks where vec.has_value()
  // and broadcast it to other ranks.
  template <class T>
  [[nodiscard]] std::optional<std::vector<T>>
  check_and_broadcast_vector(const std::optional<std::vector<T>> &vec,
                             // Parameters for debug output:
                             const std::string &vector_name,
                             const std::optional<size_t> &file_index,
                             const std::vector<std::filesystem::path> &files,
                             const El::mpi::Comm &comm = El::mpi::COMM_WORLD)
  {
    if(comm.Size() == 1)
      return vec;

    // Choose the first rank that has data
    int source_rank = vec.has_value() ? comm.Rank() : comm.Size();
    source_rank = El::mpi::AllReduce(source_rank, El::mpi::MIN, comm);

    // vector is missing on all ranks
    if(source_rank == comm.Size())
      return vec;

    std::vector<T> result = vec.value_or(std::vector<T>{});
    // broadcast vector
    {
      size_t size = result.size();
      El::mpi::Broadcast(size, source_rank, comm);

      result.resize(size);
      El::mpi::Broadcast(result.data(), size, source_rank, comm);
    }

    // Check that all non-empty vectors were the same
    {
      size_t source_file_index = file_index.value_or(files.size());
      El::mpi::Broadcast(source_file_index, source_rank, comm);

      if(vec.has_value())
        {
          ASSERT(result == vec.value(), "Found different ", vector_name,
                 " vectors in input files:\n\t", files.at(file_index.value()),
                 "\n\t", files.at(source_file_index));
        }
    }
    return result;
  }
}

Polynomial_Matrix_Program read_polynomial_matrix_program(
  const Environment &env, const fs::path &input_file,
  const int64_t max_num_poles, const Verbosity &verbosity, Timers &timers,
  const std::function<std::optional<size_t>(const fs::path &)>
    &known_num_matrices,
  std::vector<std::pair<fs::path, size_t>> *file_matrix_counts)
{
  return read_polynomial_matrix_program(
    env, std::vector{input_file}, max_num_poles, verbosity, timers,
    known_num_matrices, file_matrix_counts);
}

// Read Polynomal Matrix Program in one of the supported formats.
//
// File reading is parallelized as follows:
// 1. Input files are distributed among (groups of) processes
//    via compute_block_grid_mapping().
// 2. Within each group, matrices from input files are distributed
//    among processes in a round-robin way.
//    Each process reads its matrices and skips the rest.
// TODO: since IO is often a bottleneck, we can reduce it:
//   root of each group copies file content to a shared memory window,
//   and other processes read it.
Polynomial_Matrix_Program read_polynomial_matrix_program(
  const Environment &env, const std::vector<fs::path> &input_files,
  const int64_t max_num_poles, const Verbosity &verbosity, Timers &timers,
  const std::function<std::optional<size_t>(const fs::path &)>
    &known_num_matrices,
  std::vector<std::pair<fs::path, size_t>> *file_matrix_counts)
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
  // input path for each of the matrices
  std::vector<std::filesystem::path> block_paths;

  std::vector<fs::path> all_files;
  {
    Scoped_Timer list_timer(timers, "file_list");
    all_files = broadcast_file_list(input_files);
  }
  const size_t num_files = all_files.size();

  // Number of matrices of the files that are not parsed
  std::vector<std::optional<size_t>> known_counts(num_files);
  std::vector<size_t> files_to_parse;
  for(size_t i = 0; i < num_files; ++i)
    {
      if(known_num_matrices)
        known_counts.at(i) = known_num_matrices(all_files.at(i));
      if(!known_counts.at(i).has_value())
        files_to_parse.push_back(i);
    }
  ASSERT(!files_to_parse.empty(),
         "All input files have a known number of matrices; at least the "
         "file with the objective must be read.");

  // Parse files

  std::map<size_t, PMP_File_Parse_Result> parse_results;
  // The part bindings of this rank's group (file index, matrices of the group before it), read after the global steps.
  // Assembling every part first would make each rank wait for the slowest reader at the global steps (the matrix counts,
  // the objective and normalization) before it converted its own blocks; deferring them, a group's ranks meet only their
  // group between reading and converting. The same files, matrices and order of the group's steps, so the same bits.
  std::vector<std::pair<size_t, size_t>> deferred_parts;
  // Kept for the sampling (Output_SDP), which the same group does together
  std::unique_ptr<Mapping> mapping_holder;
  {
    Scoped_Timer parse_timer(timers, "parse");
    // Determine which processes will parse which files
    std::vector<unsigned long long> costs;
    {
      Scoped_Timer costs_timer(timers, "file_costs");
      costs = file_costs(all_files, files_to_parse);
    }
    mapping_holder = std::make_unique<Mapping>(env, files_to_parse, costs);
    const Mapping &mapping = *mapping_holder;
    // Cumulative number of matrices in all files parsed
    // by the current group of processes
    size_t num_matrices_in_group = 0;
    for(const auto file_index : mapping.file_indices)
      {
        const auto &file = all_files.at(file_index);
        // A part binding holds one matrix and no objective or normalization (read_assemble), so its count is known
        // without reading it: its assembly is deferred until after the global steps below
        if(is_part_binding(file))
          {
            deferred_parts.emplace_back(file_index, num_matrices_in_group);
            PMP_File_Parse_Result placeholder;
            placeholder.num_matrices = 1;
            parse_results.insert({file_index, std::move(placeholder)});
            num_matrices_in_group += 1;
            continue;
          }
        Scoped_Timer parse_file_timer(timers,
                                      "file_" + std::to_string(file_index)
                                        + "=" + file.filename().string());
        if(verbosity >= Verbosity::trace)
          {
            El::Output("rank=", El::mpi::Rank(), " read ", file);
          }

        // Simple round-robin for matrices across files in a given group
        auto should_parse_matrix
          = [&mapping, &num_matrices_in_group](size_t matrix_index_in_file) {
              return (num_matrices_in_group + matrix_index_in_file)
                       % mapping.mpi_comm.value.Size()
                     == mapping.mpi_comm.value.Rank();
            };

        bool should_parse_objective = mapping.mpi_comm.value.Rank() == 0;
        bool should_parse_normalization = mapping.mpi_comm.value.Rank() == 0;

        auto file_parse_result = PMP_File_Parse_Result::read(
          file, max_num_poles, should_parse_objective,
          should_parse_normalization, should_parse_matrix,
          mapping.mpi_comm.value);

        num_matrices_in_group += file_parse_result.num_matrices;

        {
          auto [it, inserted]
            = parse_results.insert({file_index, std::move(file_parse_result)});
          ASSERT(inserted, "Duplicate parsing result for ",
                 all_files.at(file_index));
        }
      }
  }

  // Total number of matrices in previous files.
  // Used to calculate matrix_index_local_to_global (= index_local + offset)
  std::vector<size_t> matrix_index_offset_per_file(num_files, 0);

  // Synhronize number of matrices in each file
  {
    Scoped_Timer sync_num_matrices_timer(timers, "sync_num_matrices");

    std::vector<size_t> num_matrices_per_file(num_files, 0);
    for(auto &[file_index, parse_result] : parse_results)
      {
        num_matrices_per_file.at(file_index) = parse_result.num_matrices;
      }
    for(size_t file_index = 0; file_index < num_files; ++file_index)
      {
        if(known_counts.at(file_index).has_value())
          num_matrices_per_file.at(file_index)
            = known_counts.at(file_index).value();
      }
    El::mpi::AllReduce(num_matrices_per_file.data(), num_files, El::mpi::MAX,
                       El::mpi::COMM_WORLD);

    matrix_index_offset_per_file.at(0) = 0;
    for(size_t file_index = 1; file_index < num_files; ++file_index)
      {
        matrix_index_offset_per_file.at(file_index)
          = matrix_index_offset_per_file.at(file_index - 1)
            + num_matrices_per_file.at(file_index - 1);
      }

    num_matrices
      = std::accumulate(num_matrices_per_file.begin(),
                        num_matrices_per_file.end(), static_cast<size_t>(0));

    if(file_matrix_counts != nullptr)
      {
        file_matrix_counts->clear();
        for(size_t file_index = 0; file_index < num_files; ++file_index)
          file_matrix_counts->emplace_back(
            all_files.at(file_index), num_matrices_per_file.at(file_index));
      }
  }

  // Get objective, normalization and polynomial vector matrices
  // + calculate block indices
  // NB: this loop moves the objective and normalization out of parse_results
  std::optional<size_t> objective_file_index;
  std::optional<size_t> normalization_file_index;
  for(auto &&[file_index, parse_result] : parse_results)
    {
      if(parse_result.objective.has_value())
        {
          if(!objective.has_value())
            {
              objective = std::move(parse_result.objective);
              objective_file_index = file_index;
            }
          else
            {
              ASSERT(objective == parse_result.objective,
                     "Found different objective vectors in input files:\n\t",
                     all_files.at(objective_file_index.value()), "\n\t",
                     all_files.at(file_index));
            }
        }
      if(parse_result.normalization.has_value())
        {
          if(!normalization.has_value())
            {
              normalization = std::move(parse_result.normalization);
              normalization_file_index = file_index;
            }
          else
            {
              ASSERT(
                normalization == parse_result.normalization,
                "Found different normalization vectors in input files:\n\t",
                all_files.at(normalization_file_index.value()), "\n\t",
                all_files.at(file_index));
            }
        }
    }

  {
    Scoped_Timer sync_objective_timer(timers, "sync_objective_normalization");
    // TODO we can store objective on one rank, no need to synchronize it
    objective = check_and_broadcast_vector(objective, "objective",
                                           objective_file_index, all_files);
    normalization = check_and_broadcast_vector(
      normalization, "normalization", normalization_file_index, all_files);
  }


  // The deferred part bindings, in the group's order (read_assemble's collectives are the group's)
  if(!deferred_parts.empty())
    {
      Scoped_Timer parse_timer(timers, "parse_parts");
      const Mapping &mapping = *mapping_holder;
      for(const auto &[file_index, matrices_before] : deferred_parts)
        {
          const auto &file = all_files.at(file_index);
          Scoped_Timer parse_file_timer(timers,
                                        "file_" + std::to_string(file_index)
                                          + "=" + file.filename().string());
          if(verbosity >= Verbosity::trace)
            {
              El::Output("rank=", El::mpi::Rank(), " read ", file);
            }
          const size_t before = matrices_before;
          auto should_parse_matrix = [&mapping, before](size_t matrix_index_in_file) {
            return (before + matrix_index_in_file) % mapping.mpi_comm.value.Size()
                   == mapping.mpi_comm.value.Rank();
          };
          auto file_parse_result = PMP_File_Parse_Result::read(
            file, max_num_poles, mapping.mpi_comm.value.Rank() == 0,
            mapping.mpi_comm.value.Rank() == 0, should_parse_matrix,
            mapping.mpi_comm.value);
          ASSERT_EQUAL(file_parse_result.num_matrices, 1, file);
          ASSERT(!file_parse_result.objective.has_value()
                   && !file_parse_result.normalization.has_value(),
                 file, ": a part binding has no objective or normalization");
          parse_results.at(file_index) = std::move(file_parse_result);
        }
    }

  for(auto &&[file_index, parse_result] : parse_results)
    {
      for(auto &[index_in_file, matrix] : parse_result.parsed_matrices)
        {
          size_t global_index
            = matrix_index_offset_per_file.at(file_index) + index_in_file;
          matrices.emplace_back(std::move(matrix));
          matrix_index_local_to_global.push_back(global_index);
          block_paths.push_back(all_files.at(file_index));
        }
    }

  ASSERT(objective.has_value(), "objective not found in input files");

  // The group's matrices and who holds each one. A file's group parses its matrices round-robin (an assembled part,
  // one matrix, on one rank of its group): the group's other ranks then help to sample them (Output_SDP).
  std::vector<std::pair<size_t, int>> group_matrices;
  {
    const El::mpi::Comm &comm = mapping_holder->mpi_comm.value;
    const int size = comm.Size();
    std::vector<unsigned long long> mine(matrix_index_local_to_global.begin(),
                                         matrix_index_local_to_global.end());
    const int count = mine.size();
    std::vector<int> counts(size), displs(size);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, comm.comm);
    int total = 0;
    for(int r = 0; r < size; ++r)
      {
        displs[r] = total;
        total += counts[r];
      }
    std::vector<unsigned long long> all(total);
    MPI_Allgatherv(mine.data(), count, MPI_UNSIGNED_LONG_LONG, all.data(),
                   counts.data(), displs.data(), MPI_UNSIGNED_LONG_LONG,
                   comm.comm);
    for(int r = 0; r < size; ++r)
      for(int j = 0; j < counts[r]; ++j)
        group_matrices.emplace_back(all[displs[r] + j], r);
    std::sort(group_matrices.begin(), group_matrices.end());
  }

  Polynomial_Matrix_Program pmp(
    std::move(objective.value()), std::move(normalization), num_matrices,
    std::move(matrices), std::move(matrix_index_local_to_global),
    std::move(block_paths));
  pmp.group_comm = std::make_shared<MPI_Comm_Wrapper>();
  swap(*pmp.group_comm, mapping_holder->mpi_comm);
  pmp.group_matrices = std::move(group_matrices);
  return pmp;
}
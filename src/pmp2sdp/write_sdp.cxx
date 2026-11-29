#include "Dual_Constraint_Group.hxx"
#include "byte_counter.hxx"
#include "Archive_Writer.hxx"
#include "write_pmp_info_json.hxx"
#include "write_sdp.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "sdpb_util/ostream/pretty_print_bytes.hxx"

#include <atomic>
#include <filesystem>
#include <fstream>
#include <future>
#include <optional>
#include <sstream>

#include <rapidjson/document.h>

#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/gzip.hpp>

namespace fs = std::filesystem;

void
write_control_json(std::ostream &output_stream, const size_t &num_blocks,
                   const std::vector<std::string> &command_arguments,
                   const std::vector<int64_t> &initial_scale_log2);

void write_objectives_json(std::ostream &output_stream,
                           const El::BigFloat &objective_const,
                           const std::vector<El::BigFloat> &dual_objective_b);

void write_normalization_json(std::ostream &output_stream,
                              const std::vector<El::BigFloat> &normalization);

void write_block_info_json(std::ostream &output_stream,
                           const Dual_Constraint_Group &group);

void write_block_data(std::ostream &output_stream,
                      const Dual_Constraint_Group &group,
                      Block_File_Format format);

void print_matrix_sizes(const int &rank, size_t N, size_t my_P,
                        size_t my_constraint_matrix_elements,
                        size_t my_bilinear_bases_elements,
                        size_t my_bilinear_pairing_block_elements,
                        size_t my_psd_elements, size_t my_schur_elements);

namespace
{
  size_t write_data_and_count_bytes(
    const fs::path &output_path,
    const std::function<void(std::ostream &)> &write_data, const bool zip,
    const bool binary = false)
  {
    byte_counter counter;
    boost::iostreams::filtering_ostream output_stream;
    output_stream.push(boost::ref(counter));
    if(zip)
      {
        // Use gzip with no compression to get a CRC
        output_stream.push(
          boost::iostreams::gzip_compressor(boost::iostreams::gzip_params(0)));
      }
    auto openmode = std::ios::out;
    if(binary)
      openmode |= std::ios::binary;
    output_stream.push(boost::iostreams::file_sink(output_path.string()),
                       openmode);
    if(!binary)
      set_stream_precision(output_stream);
    write_data(output_stream);
    ASSERT(output_stream.good(), "Error when writing to: ", output_path);
    return counter.num_bytes;
  }

  fs::path get_block_info_path(const fs::path &temp_dir, size_t block_index)
  {
    return temp_dir / El::BuildString("block_info_", block_index, ".json");
  }

  fs::path get_block_data_path(const fs::path &temp_dir, size_t block_index,
                               Block_File_Format format)
  {
    std::string name = El::BuildString("block_data_", block_index);
    switch(format)
      {
      case Block_File_Format::json: name += ".json"; break;
      case Block_File_Format::bin: name += ".bin"; break;
      default: RUNTIME_ERROR("Unsupported Block_File_Format: ", format);
      }
    return temp_dir / name;
  }

  fs::path get_control_path(const fs::path &temp_dir)
  {
    return temp_dir / "control.json";
  }
  fs::path get_objectives_path(const fs::path &temp_dir)
  {
    return temp_dir / "objectives.json";
  }
  fs::path get_pmp_info_path(const fs::path &temp_dir)
  {
    return temp_dir / "pmp_info.json";
  }
  fs::path get_normalization_path(const fs::path &temp_dir)
  {
    return temp_dir / "normalization.json";
  }

  void archive_gzipped_file(const fs::path &path, const int64_t &num_bytes,
                            Archive_Writer &writer)
  {
    boost::iostreams::filtering_stream<boost::iostreams::input> input_stream;
    input_stream.push(boost::iostreams::gzip_decompressor());
    input_stream.push(boost::iostreams::file_source(path.string()));

    writer.write_entry(Archive_Entry(path, num_bytes), input_stream);
  }

  void
  write_to_zip(const fs::path &output_path, const Output_SDP &sdp,
               const Block_File_Format output_format, const fs::path &temp_dir,
               const size_t num_control_bytes,
               const size_t num_objectives_bytes,
               const size_t num_pmp_info_bytes,
               const std::optional<size_t> num_normalization_bytes,
               const std::vector<size_t> &block_info_sizes,
               const std::vector<size_t> &block_data_sizes, Timers &timers)
  {
    // write all files to sdp.zip archive
    Scoped_Timer zip_timer(timers, "zip");
    Archive_Writer writer(output_path);
    // control.json
    {
      Scoped_Timer control_timer(timers, "control");
      auto control_path = get_control_path(temp_dir);
      archive_gzipped_file(control_path, num_control_bytes, writer);
      fs::remove(control_path);
    }
    // objectives.json
    {
      Scoped_Timer objectives_timer(timers, "objectives");
      auto objectives_path = get_objectives_path(temp_dir);
      archive_gzipped_file(objectives_path, num_objectives_bytes, writer);
      fs::remove(objectives_path);
    }
    // pmp_info.json
    {
      Scoped_Timer objectives_timer(timers, "pmp_info");
      auto pmp_info_path = get_pmp_info_path(temp_dir);
      archive_gzipped_file(pmp_info_path, num_pmp_info_bytes, writer);
      fs::remove(pmp_info_path);
    }
    // normalization.json
    if(num_normalization_bytes.has_value())
      {
        Scoped_Timer normalization_timer(timers, "normalization");
        auto normalization_path = get_normalization_path(temp_dir);
        archive_gzipped_file(normalization_path,
                             num_normalization_bytes.value(), writer);
        fs::remove(normalization_path);
      }

    // block_info_XXX.json
    {
      Scoped_Timer block_info_timer(timers, "block_info");

      // We add block_info before all block_data,
      // so that SDPB can read them fast and skip the rest of archive
      for(size_t block_index = 0; block_index != sdp.num_blocks; ++block_index)
        {
          Scoped_Timer index_timer(timers, std::to_string(block_index));
          const auto block_info_path
            = get_block_info_path(temp_dir, block_index);
          archive_gzipped_file(block_info_path,
                               block_info_sizes.at(block_index), writer);
          fs::remove(block_info_path);
        }
    }
    // block_data_XXX.bin (or .json)
    {
      Scoped_Timer block_data_timer(timers, "block_data");
      for(size_t block_index = 0; block_index != sdp.num_blocks; ++block_index)
        {
          Scoped_Timer index_timer(timers, std::to_string(block_index));
          const auto block_data_path
            = get_block_data_path(temp_dir, block_index, output_format);
          archive_gzipped_file(block_data_path,
                               block_data_sizes.at(block_index), writer);
          fs::remove(block_data_path);
        }
    }
  }

  // Call f(i) for i in [0, n) from several threads. File system metadata
  // operations (stat, link) on Lustre take ~10 ms each, and Lustre serves
  // concurrent requests from one client.
  template <class F> void parallel_for_index(const size_t n, const F &f)
  {
    const size_t num_threads = std::min<size_t>(n, 16);
    std::atomic<size_t> next(0);
    std::vector<std::future<void>> futures;
    for(size_t t = 0; t < num_threads; ++t)
      futures.push_back(std::async(std::launch::async, [&] {
        for(size_t i; (i = next++) < n;)
          f(i);
      }));
    // get() rethrows exceptions from the threads
    for(auto &future : futures)
      future.get();
  }

  // Hard link from_path to to_path, or copy it if linking fails
  // (e.g. across filesystems). Returns the size of a copy, and nothing for
  // a link: a link is the old SDP's own file, whose size was checked when
  // that SDP was written. On a parallel filesystem such as Lustre the size
  // of a just-linked file costs a round trip to the object servers: for
  // 602 reused files that was 2.6-2.8 s of a reuse call with 16 threads
  // (11-22 s serially), against 0.5 s for the links themselves.
  std::optional<size_t>
  link_or_copy(const fs::path &from_path, const fs::path &to_path)
  {
    std::error_code ec;
    fs::create_hard_link(from_path, to_path, ec);
    if(!ec)
      return std::nullopt;
    fs::copy_file(from_path, to_path);
    return fs::file_size(to_path);
  }

  std::optional<std::string> read_file_if_exists(const fs::path &path)
  {
    if(!fs::exists(path))
      return std::nullopt;
    std::ifstream in(path, std::ios::binary);
    ASSERT(in.good(), "Failed to open ", path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  // --reuseSdp, before anything is written: every block depends on the
  // normalization, and the reused blocks have the old objective's length,
  // so they are valid only if neither changed. Rank 0 reads the old files.
  void check_reused_sdp(
    const std::optional<std::vector<El::BigFloat>> &normalization,
    const size_t objective_length, const Reused_SDP &reuse)
  {
    if(El::mpi::Rank() != 0)
      return;
    std::optional<std::string> new_normalization;
    if(normalization.has_value())
      {
        std::ostringstream os;
        write_normalization_json(os, normalization.value());
        new_normalization = os.str();
      }
    ASSERT(read_file_if_exists(reuse.normalization_path())
             == new_normalization,
           "--reuseSdp: the normalization differs from the one in ",
           reuse.normalization_path(),
           " (or was not found in the input files that were read)");

    const auto old_objectives_path = get_objectives_path(reuse.old_sdp);
    const auto old_objectives = read_file_if_exists(old_objectives_path);
    ASSERT(old_objectives.has_value(), "--reuseSdp: ", old_objectives_path,
           " not found");
    rapidjson::Document document;
    document.Parse(old_objectives->c_str());
    ASSERT(!document.HasParseError() && document.IsObject()
             && document.HasMember("b") && document["b"].IsArray(),
           "--reuseSdp: cannot read the objective from ",
           old_objectives_path);
    ASSERT_EQUAL(size_t(document["b"].Size()), objective_length,
                 "--reuseSdp: the objective's length differs from the one "
                 "in ",
                 old_objectives_path);
  }

  void check_file_size(const fs::path &file_path, const size_t expected_size)
  {
    ASSERT_EQUAL(file_size(file_path), expected_size, DEBUG_STRING(file_path));
  }

  void check_sdp_directory(const fs::path &temp_dir, size_t num_blocks,
                           Block_File_Format output_format,
                           const size_t num_control_bytes,
                           const size_t num_objectives_bytes,
                           const size_t num_pmp_info_bytes,
                           const std::optional<size_t> num_normalization_bytes,
                           const std::vector<size_t> &block_info_sizes,
                           const std::vector<size_t> &block_data_sizes,
                           const std::vector<char> &linked, Timers &timers)
  {
    Scoped_Timer timer(timers, "check_sdp_dir");
    if(El::mpi::Rank() != 0)
      return;

    // Check
    {
      Scoped_Timer file_count_timer(timers, "file_count");
      size_t file_count = 0;
      for([[maybe_unused]] const auto &it : fs::directory_iterator(temp_dir))
        {
          ++file_count;
        }
      // control.json + objectives.json + pmp_info.json + (block_info_XXX + block_data_XXX)
      size_t expected_file_count = 3 + 2 * num_blocks;
      // + optional normalization.json
      if(num_normalization_bytes.has_value())
        expected_file_count += 1;
      ASSERT_EQUAL(file_count, expected_file_count, temp_dir,
                   " contains wrong number of files.");
    }

    {
      Scoped_Timer file_sizes_timer(timers, "file_sizes");
      check_file_size(get_control_path(temp_dir), num_control_bytes);
      check_file_size(get_objectives_path(temp_dir), num_objectives_bytes);
      check_file_size(get_pmp_info_path(temp_dir), num_pmp_info_bytes);
      if(num_normalization_bytes.has_value())
        {
          check_file_size(get_normalization_path(temp_dir),
                          num_normalization_bytes.value());
        }
      // a linked block (--reuseSdp) is the old SDP's file: only counted
      parallel_for_index(num_blocks, [&](const size_t i) {
        if(linked.at(i))
          return;
        check_file_size(get_block_info_path(temp_dir, i),
                        block_info_sizes.at(i));
        check_file_size(get_block_data_path(temp_dir, i, output_format),
                        block_data_sizes.at(i));
      });
    }
  }
}

void write_sdp(const fs::path &output_path, const Output_SDP &sdp,
               const Polynomial_Matrix_Program &pmp,
               Block_File_Format block_file_format, bool zip, Timers &timers,
               const Verbosity verbosity, const Reused_SDP *reuse)
{
  Scoped_Timer write_timer(timers, "write_sdp");
  SDP_Block_Writer writer(output_path, sdp.num_blocks, block_file_format, zip,
                          timers, reuse, sdp.normalization,
                          sdp.dual_objective_b.size());
  {
    Scoped_Timer block_files_timer(timers, "block_files");
    for(const auto &group : sdp.dual_constraint_groups)
      writer.write_block(group);
  }
  writer.finish(sdp, PMP_Info(pmp).blocks, verbosity);
}

SDP_Block_Writer::SDP_Block_Writer(
  const fs::path &output_path, const size_t num_blocks,
  const Block_File_Format block_file_format, const bool zip, Timers &timers,
  const Reused_SDP *reuse,
  const std::optional<std::vector<El::BigFloat>> &normalization,
  const size_t objective_length, const bool output_paths_cleared)
    : output_path(output_path),
      temp_dir(output_path),
      num_blocks(num_blocks),
      block_file_format(block_file_format),
      zip(zip),
      timers(timers),
      reuse(reuse),
      objective_length(objective_length),
      block_info_sizes(num_blocks, 0),
      block_data_sizes(num_blocks, 0)
{
  ASSERT(reuse == nullptr || !zip, "--reuseSdp does not support --zip");
  if(reuse != nullptr)
    check_reused_sdp(normalization, objective_length, *reuse);

  temp_dir += "_temp";
  if(!output_paths_cleared)
    clear_output_paths(output_path, timers);
}

void SDP_Block_Writer::clear_output_paths(const fs::path &output_path,
                                          Timers &timers)
{
  fs::path temp_dir(output_path);
  temp_dir += "_temp";
  Scoped_Timer clear_timer(timers, "clear_output_paths");
  if(El::mpi::Rank() == 0)
    {
      if(fs::remove_all(temp_dir) != 0)
        PRINT_WARNING("Temporary directory ", temp_dir,
                      " exists and will be overwritten.");
      if(fs::remove_all(output_path) != 0)
        PRINT_WARNING("Output path ", output_path,
                      " exists and will be overwritten.");

      fs::create_directories(temp_dir);
    }

  // All ranks should wait until root clears the directories before writing.
  Scoped_Timer mpi_barrier_timer(timers, "mpi_barrier");
  El::mpi::Barrier();
}

void SDP_Block_Writer::write_block(const Dual_Constraint_Group &group)
{
  const size_t width = group.matrix_width();
  ASSERT_EQUAL(width, objective_length);
  ASSERT(group.block_index < num_blocks);
  {
    Scoped_Timer block_info_timer(
      timers, "block_info_" + std::to_string(group.block_index));
    const auto block_info_path
      = get_block_info_path(temp_dir, group.block_index);
    block_info_sizes.at(group.block_index) = write_data_and_count_bytes(
      block_info_path,
      [&](std::ostream &os) { write_block_info_json(os, group); }, zip);
  }

  {
    Scoped_Timer block_data_timer(
      timers, "block_data_" + std::to_string(group.block_index));
    const auto block_data_path
      = get_block_data_path(temp_dir, group.block_index, block_file_format);
    block_data_sizes.at(group.block_index) = write_data_and_count_bytes(
      block_data_path,
      [&](std::ostream &os) {
        write_block_data(os, group, block_file_format);
      },
      zip, block_file_format == Block_File_Format::bin);
  }

  // for print_matrix_sizes
  my_P += group.constraint_constants.size();
  my_constraint_matrix_elements += width * group.constraint_constants.size();
  my_bilinear_bases_elements += group.bilinear_bases[0].MemorySize()
                                + group.bilinear_bases[1].MemorySize();
  // variables stored in Block_Info
  const size_t dimensions = group.dim;
  const size_t num_points = group.num_points; // see write_blocks()
  // See Block_Info::schur_block_sizes()
  const size_t schur_width = num_points * dimensions * (dimensions + 1) / 2;
  my_schur_elements += schur_width * schur_width;
  // See Block_Info::bilinear_pairing_block_sizes()
  // two blocks, each one has same size
  const size_t bilinear_pairing_block_width = num_points * dimensions;
  my_bilinear_pairing_block_elements
    += 2 * bilinear_pairing_block_width * bilinear_pairing_block_width;
  // See Block_Info::psd_matrix_block_sizes()
  // for each group we have two psd square matrix blocks, with width
  // psd_even and psd_odd
  const auto psd_even = dimensions * ((num_points + 1) / 2);
  const auto psd_odd = dimensions * num_points - psd_even;
  my_psd_elements += psd_even * psd_even + psd_odd * psd_odd;
}

void SDP_Block_Writer::finish(const Output_SDP &sdp,
                              const std::vector<PVM_Info> &pvm_infos,
                              const Verbosity verbosity)
{
  ASSERT_EQUAL(sdp.num_blocks, num_blocks);
  ASSERT_EQUAL(sdp.dual_objective_b.size(), objective_length);
  const int rank = El::mpi::Rank();
  // Blocks reused from an old SDP: link them under their new indices.
  // linked[i] (rank 0): both files of block i are links, with no size
  // recorded.
  std::vector<char> linked(num_blocks, 0);
  if(reuse != nullptr && rank == 0)
    {
      Scoped_Timer reuse_timer(timers, "link_reused_blocks");
      parallel_for_index(num_blocks, [&](const size_t block_index) {
        const auto &old_index = reuse->new_to_old.at(block_index);
        if(!old_index.has_value())
          return;
        const auto info_size = link_or_copy(
          get_block_info_path(reuse->old_sdp, old_index.value()),
          get_block_info_path(temp_dir, block_index));
        const auto data_size = link_or_copy(
          get_block_data_path(reuse->old_sdp, old_index.value(),
                              block_file_format),
          get_block_data_path(temp_dir, block_index, block_file_format));
        // a copy has its size; a link of one file and a copy of the other
        // gets both sizes (the link's is read: rare, off the fast path)
        if(!info_size.has_value() && !data_size.has_value())
          {
            linked.at(block_index) = 1;
            return;
          }
        block_info_sizes.at(block_index)
          = info_size.has_value()
              ? info_size.value()
              : fs::file_size(get_block_info_path(temp_dir, block_index));
        block_data_sizes.at(block_index)
          = data_size.has_value()
              ? data_size.value()
              : fs::file_size(get_block_data_path(temp_dir, block_index,
                                                  block_file_format));
      });
    }

  std::vector<PVM_Info> pmp_info_blocks;
  {
    Scoped_Timer synchronize_pmp_info_timer(timers, "synchronize_pmp_info");
    pmp_info_blocks
      = synchronize_pmp_info_blocks(PMP_Info(num_blocks, pvm_infos));
  }

  {
    Scoped_Timer reduce_timer(timers, "mpi_reduce_block_sizes");

    // for validation:
    auto block_info_sizes_max = block_info_sizes;

    El::mpi::Reduce(block_info_sizes.data(), block_info_sizes.size(),
                    El::mpi::SUM, 0, El::mpi::COMM_WORLD);
    El::mpi::Reduce(block_data_sizes.data(), block_data_sizes.size(),
                    El::mpi::SUM, 0, El::mpi::COMM_WORLD);

    // Validate sizes.
    // For each block, block_info_sizes[block] is positive on exaclty one rank
    // and equals zero on all other ranks.
    // Thus, MPI_Reduce block_info_sizes with SUM and with MAX
    // should yield the same result.
    El::mpi::Reduce(block_info_sizes_max.data(), block_info_sizes_max.size(),
                    El::mpi::MAX, 0, El::mpi::COMM_WORLD);
    if(El::mpi::Rank() == 0)
      {
        for(size_t block_index = 0; block_index < block_info_sizes.size();
            ++block_index)
          {
            ASSERT_EQUAL(block_info_sizes.at(block_index),
                         block_info_sizes_max.at(block_index), "block_",
                         block_index,
                         " has been processed by more than one rank!");
            // a linked block was written by no rank
            if(linked.at(block_index))
              {
                ASSERT(block_info_sizes.at(block_index) == 0
                         && block_data_sizes.at(block_index) == 0,
                       "block_", block_index,
                       " was both reused and written by a rank!");
                continue;
              }
            ASSERT(block_info_sizes.at(block_index) != 0, "block_info_",
                   block_index, " size is zero");
            ASSERT(block_data_sizes.at(block_index) != 0, "block_data_",
                   block_index, " size is zero");
          }
      }
  }
  if(verbosity >= Verbosity::debug)
    {
      print_matrix_sizes(rank, objective_length, my_P,
                         my_constraint_matrix_elements,
                         my_bilinear_bases_elements,
                         my_bilinear_pairing_block_elements, my_psd_elements,
                         my_schur_elements);
    }
  if(rank == 0)
    {
      // write control.json and objectives.json
      size_t num_control_bytes = write_data_and_count_bytes(
        get_control_path(temp_dir),
        [&](std::ostream &os) {
          write_control_json(os, sdp.num_blocks, sdp.command_arguments,
                             sdp.initial_scale_log2);
        },
        zip);
      size_t num_objectives_bytes = write_data_and_count_bytes(
        get_objectives_path(temp_dir),
        [&](std::ostream &os) {
          write_objectives_json(os, sdp.objective_const, sdp.dual_objective_b);
        },
        zip);
      size_t num_pmp_info_bytes = write_data_and_count_bytes(
        get_pmp_info_path(temp_dir),
        [&](std::ostream &os) {
          if(reuse != nullptr)
            write_pmp_info_json(os, pmp_info_blocks, *reuse);
          else
            write_pmp_info_json(os, pmp_info_blocks);
        },
        zip);
      std::optional<size_t> num_normalization_bytes;
      if(sdp.normalization.has_value())
        {
          num_normalization_bytes = write_data_and_count_bytes(
            get_normalization_path(temp_dir),
            [&](std::ostream &os) {
              write_normalization_json(os, sdp.normalization.value());
            },
            zip);
        }

      if(zip)
        {
          write_to_zip(output_path, sdp, block_file_format, temp_dir,
                       num_control_bytes, num_objectives_bytes,
                       num_pmp_info_bytes, num_normalization_bytes,
                       block_info_sizes, block_data_sizes, timers);
          // Do not call remove_all() to ensure that we
          // don't remove anything useful.
          // This function will fail if temp_dir is not empty.
          fs::remove(temp_dir);
        }
      else
        {
          check_sdp_directory(temp_dir, sdp.num_blocks, block_file_format,
                              num_control_bytes, num_objectives_bytes,
                              num_pmp_info_bytes, num_normalization_bytes,
                              block_info_sizes, block_data_sizes, linked,
                              timers);
          fs::rename(temp_dir, output_path);
        }
    }
}

void print_matrix_sizes(const int &rank, const size_t N, const size_t my_P,
                        const size_t my_constraint_matrix_elements,
                        const size_t my_bilinear_bases_elements,
                        const size_t my_bilinear_pairing_block_elements,
                        const size_t my_psd_elements,
                        const size_t my_schur_elements)
{
  if(rank == 0)
    {
      El::Output("---------------------");
      El::Output("Matrix sizes and RAM estimates:");
      El::Output("---------------------");
    }

  // Hereafter XXX_elements means number of nonzero elements in XXX
  ASSERT(my_P * N == my_constraint_matrix_elements,
         "sum(P'*N) != #(B bands): P'=", my_P, ", N=", N,
         "#(B bands)=", my_constraint_matrix_elements);

  // NB: Reduce should be called on all ranks, its result used only on rank 0!
  auto reduce_sum = [](size_t item) {
    return El::mpi::Reduce(item, El::mpi::SUM, 0, El::mpi::COMM_WORLD);
  };

  size_t B_matrix_elements = reduce_sum(my_constraint_matrix_elements);
  size_t bilinear_pairing_block_elements
    = reduce_sum(my_bilinear_pairing_block_elements);
  size_t psd_blocks_elements = reduce_sum(my_psd_elements);
  size_t schur_elements = reduce_sum(my_schur_elements);
  size_t P = reduce_sum(my_P);
  size_t bilinear_bases_elements = reduce_sum(my_bilinear_bases_elements);

  if(rank == 0)
    {
      // BigFloat stores some data members + pointer to limbs.
      // See also https://gmplib.org/manual/Float-Internals
      const size_t big_float_bytes
        = sizeof(El::BigFloat) + El::gmp::num_limbs * sizeof(mp_limb_t);

      size_t Q_matrix_size = N * N;
      size_t total_size
        = 2 * B_matrix_elements + 9 * psd_blocks_elements + 2 * schur_elements
          + 2 * bilinear_pairing_block_elements + Q_matrix_size;

      std::vector<std::pair<std::string, size_t>> sizes{
        {"P (primal objective)", P},
        {"N (dual objective)", N},
        {"B matrix (PxN) - free_var_matrix, schur_off_diagonal",
         B_matrix_elements},
        {"Q matrix (NxN)", Q_matrix_size},
        {"Bilinear bases", bilinear_bases_elements},
        {"Bilinear pairing blocks - A_x_inv, A_y",
         bilinear_pairing_block_elements},
        // R,Z - from compute_search_direction(), TODO we shall account for them only if peak usage is there.
        {"PSD blocks - X, Y, primal_residues, X_chol, Y_chol, dX, dY, XY, R, "
         "Z",
         psd_blocks_elements},
        {"Schur (PxP block diagonal) - schur_complement, "
         "schur_complement_cholesky",
         schur_elements},
        {"Total (without shared windows) = 2#(B) + 10#(PSD) + 2#(S) + "
         "2#(Bilinear pairing) + #(Q)",
         total_size},
      };

      El::Output("BigFloat, bytes: ", big_float_bytes);
      for(auto &[key, value] : sizes)
        {
          El::Output(key, ": ", value, " elements, ",
                     pretty_print_bytes(value * big_float_bytes, true));
        }
      El::Output(
        "NB: in addition to that, SDPB will allocate shared memory "
        "windows (for calculating Q), within --maxSharedMemory limit.");
      El::Output("---------------------");
    }
}

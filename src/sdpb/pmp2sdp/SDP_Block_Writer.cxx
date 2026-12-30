#include "SDP_Block_Writer.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "byte_counter.hxx"
#include "make_problem_record.hxx"
#include "output_paths.hxx"
#include "write_block_data.hxx"
#include "write_pmp_info_json.hxx"
#include "write_to_zip.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>

#include <algorithm>
#include <atomic>
#include <future>
#include <optional>
#include <string>
#include <utility>

namespace Sdpb
{
namespace fs = std::filesystem;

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
  SDPB_ASSERT(output_stream.good(), "Error when writing to: ", output_path);
  return counter.num_bytes;
}

std::vector<size_t>
blocks_with_scaling_factors(const std::vector<PVM_Info> &pvm_infos,
                            const Reused_SDP *reuse)
{
  std::vector<size_t> result;
  for(size_t i = 0; i < pvm_infos.size(); ++i)
    if(!pvm_infos[i].encoding_scaling_factors.empty()
       || (reuse != nullptr && reuse->has_encoding_scaling_factors(i)))
      result.push_back(i);
  return result;
}

// Calls f(i) for i in [0, n) from several threads. On a parallel file system
// a link or the size of a file takes milliseconds, and many can be asked for
// at once.
template <class F> void parallel_for_files(const size_t n, const F &f)
{
  constexpr size_t max_threads = 16;
  const size_t num_threads = std::min(n, max_threads);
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

// Makes to_path a hard link to from_path, or a copy of it if that fails (e.g.
// across filesystems). Returns whether it is a link.
bool link_or_copy(const fs::path &from_path, const fs::path &to_path)
{
  std::error_code error;
  fs::create_hard_link(from_path, to_path, error);
  if(!error)
    return true;
  fs::copy_file(from_path, to_path);
  return false;
}

void check_file_size(const fs::path &file_path, const size_t expected_size)
{
  SDPB_ASSERT_EQUAL(file_size(file_path), expected_size,
                    SDPB_DEBUG_STRING(file_path));
}

fs::path temporary_directory(const fs::path &output_path)
{
  return path_beside(output_path, "_temp");
}
}

std::vector<fs::path>
SDP_Block_Writer::cleared_paths(const fs::path &output_path)
{
  return {output_path, temporary_directory(output_path)};
}

Prepared_Output::Prepared_Output(const fs::path &output, Timers &timers)
    : output_path(without_trailing_separator(output)),
      temp_dir(temporary_directory(output_path))
{
  Scoped_Timer clear_timer(timers, "clear_output_paths");
  if(mpi::Rank() == 0)
    {
      // Nothing is removed if one of the two must stay
      for(const auto &path : SDP_Block_Writer::cleared_paths(output_path))
        check_can_be_replaced(path);
      if(remove_output(temp_dir) != 0)
        SDPB_PRINT_WARNING("Temporary directory ", temp_dir,
                           " exists and will be overwritten.");

      fs::create_directories(temp_dir);
    }

  // All ranks should wait until root clears the directories before writing.
  Scoped_Timer mpi_barrier_timer(timers, "mpi_barrier");
  mpi::Barrier();
}

SDP_Block_Writer::SDP_Block_Writer(Prepared_Output output,
                                   const size_t num_blocks,
                                   const Block_File_Format format,
                                   const bool zip, const mp_bitcnt_t precision,
                                   Timers &timers, const Reused_SDP *reuse)
    : output_path(std::move(output.output_path)),
      temp_dir(std::move(output.temp_dir)),
      num_blocks(num_blocks),
      format(format),
      zip(zip),
      precision(precision),
      timers(timers),
      reuse(reuse),
      file_sizes(num_blocks)
{
  SDPB_ASSERT(reuse == nullptr || !zip,
              "The files of reused blocks cannot be put into a zip archive");
}

void SDP_Block_Writer::write_block(const Dual_Constraint_Group &group)
{
  const size_t block_index = group.block_index;
  SDPB_ASSERT(block_index < num_blocks, SDPB_DEBUG_STRING(block_index),
              SDPB_DEBUG_STRING(num_blocks));
  {
    Scoped_Timer block_info_timer(timers,
                                  "block_info_" + std::to_string(block_index));
    file_sizes.block_info.at(block_index) = write_data_and_count_bytes(
      block_info_path(temp_dir, block_index),
      [&](std::ostream &os) { write_block_info_json(os, group); }, zip);
  }
  {
    Scoped_Timer block_data_timer(timers,
                                  "block_data_" + std::to_string(block_index));
    file_sizes.block_data.at(block_index) = write_data_and_count_bytes(
      block_data_path(temp_dir, block_index, format),
      [&](std::ostream &os) {
        write_block_data(os, group, format, precision);
      },
      zip, format == Block_File_Format::bin);
  }
  matrix_sizes.add(group);
}

void SDP_Block_Writer::finish(const Output_SDP &sdp,
                              const std::vector<PVM_Info> &pvm_infos,
                              const Verbosity verbosity,
                              const Extra_Files &extra_files)
{
  SDPB_ASSERT(!extra_files || !zip,
              "Extra files are not written to a zip archive");
  SDPB_ASSERT_EQUAL(sdp.num_blocks, num_blocks);
  matrix_sizes.check_width(sdp.dual_objective_b.size());

  std::vector<bool> is_linked(num_blocks, false);
  if(reuse != nullptr && mpi::Rank() == 0)
    is_linked = link_reused_blocks();

  const auto all_pvm_infos = [&] {
    Scoped_Timer timer(timers, "synchronize_pmp_info");
    return gather_pmp_info(PMP_Info(num_blocks, pvm_infos));
  }();
  reduce_block_file_sizes(is_linked);
  if(verbosity >= Verbosity::debug)
    matrix_sizes.print(sdp.dual_objective_b.size());

  if(mpi::Rank() != 0)
    return;
  write_json_files(sdp, all_pvm_infos);
  // Reading and writing overlap. Even the last input can still fail, so
  // keep the previous SDP until its replacement has passed all checks.
  const auto publish = [&](const fs::path &source) {
    if(remove_output(output_path) != 0)
      SDPB_PRINT_WARNING("Output path ", output_path,
                         " exists and will be overwritten.");
    fs::rename(source, output_path);
  };
  if(zip)
    {
      const auto archive = temp_dir / "sdp.zip";
      write_to_zip(archive, temp_dir, format, file_sizes, timers);
      publish(archive);
      // Do not call remove_all() to ensure that we
      // don't remove anything useful.
      // This function will fail if temp_dir is not empty.
      fs::remove(temp_dir);
      return;
    }
  check_directory(is_linked);
  if(extra_files)
    {
      Scoped_Timer extra_timer(timers, "extra_files");
      extra_files(temp_dir);
    }
  publish(temp_dir);
}

// Links the files of the reused blocks under their new indices, or copies
// them. Returns for each block whether both its files are links. The size of
// a link is not looked up: it is the old SDP's own file, and on a parallel
// file system the size of a new link takes much longer than the link.
std::vector<bool> SDP_Block_Writer::link_reused_blocks()
{
  Scoped_Timer reuse_timer(timers, "link_reused_blocks");
  // Not vector<bool>, whose elements cannot be written by several threads
  std::vector<char> is_linked(num_blocks, false);
  parallel_for_files(num_blocks, [&](const size_t block_index) {
    const auto &old_index = reuse->new_to_old.at(block_index);
    if(!old_index.has_value())
      return;
    const auto info_path = block_info_path(temp_dir, block_index);
    const auto data_path = block_data_path(temp_dir, block_index, format);
    const bool info_linked = link_or_copy(
      block_info_path(reuse->old_sdp, old_index.value()), info_path);
    const bool data_linked = link_or_copy(
      block_data_path(reuse->old_sdp, old_index.value(), format), data_path);
    if(info_linked && data_linked)
      {
        is_linked.at(block_index) = true;
        return;
      }
    file_sizes.block_info.at(block_index) = fs::file_size(info_path);
    file_sizes.block_data.at(block_index) = fs::file_size(data_path);
  });
  return {is_linked.begin(), is_linked.end()};
}

// Collects the sizes on rank 0, and checks there that each block was written
// by one rank or linked
void SDP_Block_Writer::reduce_block_file_sizes(
  const std::vector<bool> &is_linked)
{
  Scoped_Timer reduce_timer(timers, "mpi_reduce_block_sizes");
  auto &info_sizes = file_sizes.block_info;
  auto &data_sizes = file_sizes.block_data;
  auto info_sizes_max = info_sizes;
  const auto reduce = [](std::vector<size_t> &sizes, const MPI_Op op) {
    mpi::Reduce(sizes.data(), sizes.size(), op, 0, mpi::COMM_WORLD);
  };
  reduce(info_sizes, mpi::SUM);
  reduce(data_sizes, mpi::SUM);
  // The size is positive on exactly one rank if the sum equals the maximum
  reduce(info_sizes_max, mpi::MAX);
  if(mpi::Rank() != 0)
    return;
  for(size_t block_index = 0; block_index < num_blocks; ++block_index)
    {
      const auto info_size = info_sizes[block_index];
      const auto data_size = data_sizes[block_index];
      SDPB_ASSERT_EQUAL(info_size, info_sizes_max[block_index], "block_",
                        block_index,
                        " has been processed by more than one rank!");
      if(is_linked[block_index])
        {
          SDPB_ASSERT(info_size == 0 && data_size == 0, "block_", block_index,
                      " was both reused and written by a rank!");
          continue;
        }
      SDPB_ASSERT(info_size != 0, "block_info_", block_index, " size is zero");
      SDPB_ASSERT(data_size != 0, "block_data_", block_index, " size is zero");
    }
}

void SDP_Block_Writer::write_json_files(const Output_SDP &sdp,
                                        const std::vector<PVM_Info> &pvm_infos)
{
  file_sizes.control = write_data_and_count_bytes(
    control_path(temp_dir),
    [&](std::ostream &os) {
      write_control_json(
        os, sdp,
        sdp.has_working_basis
          ? std::optional(blocks_with_scaling_factors(pvm_infos, reuse))
          : std::nullopt,
        make_problem_record(sdp, pvm_infos, reuse));
    },
    zip);
  file_sizes.objectives = write_data_and_count_bytes(
    objectives_path(temp_dir),
    [&](std::ostream &os) {
      write_objectives_json(os, sdp.objective_const, sdp.dual_objective_b);
    },
    zip);
  file_sizes.pmp_info = write_data_and_count_bytes(
    pmp_info_path(temp_dir),
    [&](std::ostream &os) { write_pmp_info_json(os, pvm_infos, reuse); }, zip);
  if(sdp.normalization.has_value())
    file_sizes.normalization = write_data_and_count_bytes(
      normalization_path(temp_dir),
      [&](std::ostream &os) {
        write_normalization_json(os, sdp.normalization.value(),
                                 sdp.eliminated_component);
      },
      zip);
}

void SDP_Block_Writer::check_directory(const std::vector<bool> &is_linked)
{
  Scoped_Timer timer(timers, "check_sdp_dir");
  {
    Scoped_Timer file_count_timer(timers, "file_count");
    const size_t file_count = std::distance(fs::directory_iterator(temp_dir),
                                            fs::directory_iterator());
    // control.json + objectives.json + pmp_info.json + (block_info_XXX + block_data_XXX)
    size_t expected_file_count = 3 + 2 * num_blocks;
    // + optional normalization.json
    if(file_sizes.normalization.has_value())
      expected_file_count += 1;
    SDPB_ASSERT_EQUAL(file_count, expected_file_count, temp_dir,
                      " contains wrong number of files.");
  }

  Scoped_Timer file_sizes_timer(timers, "file_sizes");
  check_file_size(control_path(temp_dir), file_sizes.control);
  check_file_size(objectives_path(temp_dir), file_sizes.objectives);
  check_file_size(pmp_info_path(temp_dir), file_sizes.pmp_info);
  if(file_sizes.normalization.has_value())
    check_file_size(normalization_path(temp_dir),
                    file_sizes.normalization.value());
  parallel_for_files(num_blocks, [&](const size_t i) {
    if(is_linked[i])
      return;
    check_file_size(block_info_path(temp_dir, i), file_sizes.block_info.at(i));
    check_file_size(block_data_path(temp_dir, i, format),
                    file_sizes.block_data.at(i));
  });
}
}

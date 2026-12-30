#include "Dual_Constraint_Group.hxx"
#include "byte_counter.hxx"
#include "SDP_Files.hxx"
#include "write_to_zip.hxx"
#include "Matrix_Sizes.hxx"
#include "output_paths.hxx"
#include "write_pmp_info_json.hxx"
#include "write_sdp.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include <filesystem>
#include <map>

#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/gzip.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
Problem_Record make_problem_record(const Output_SDP &sdp,
                                   const std::vector<PVM_Info> &pvm_infos)
{
  Problem_Record result;
  if(sdp.normalization)
    result.eliminated = max_normalization_index(*sdp.normalization);
  std::map<fs::path, size_t> num_matrices;
  for(const auto &info : pvm_infos)
    result.blocks.push_back({info.block_path.filename().string(),
                             num_matrices[info.block_path]++, info.dim,
                             info.sample_points.size(), info.label});
  return result;
}
}

void write_control_json(std::ostream &output_stream, const size_t &num_blocks,
                        const std::vector<std::string> &command_arguments,
                        const Problem_Record &problem);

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
}

void write_sdp(const fs::path &output, const Output_SDP &sdp,
               const Polynomial_Matrix_Program &pmp,
               Block_File_Format block_file_format, bool zip, Timers &timers,
               const Verbosity verbosity)
{
  Scoped_Timer write_timer(timers, "write_sdp");
  const fs::path output_path = without_trailing_separator(output);

  const int rank = El::mpi::Rank();

  const fs::path temp_dir = temporary_directory(output_path);
  {
    Scoped_Timer clear_timer(timers, "clear_output_paths");
    if(rank == 0)
      {
        // First the parent: before "new" exists, the check can't see what is
        // at "new/../sdp"
        if(output_path.has_parent_path())
          fs::create_directories(output_path.parent_path());
        check_output_can_be_replaced(output_path);
        if(fs::remove_all(temp_dir) != 0)
          SDPB_PRINT_WARNING("Temporary directory ", temp_dir,
                        " exists and will be overwritten.");
        if(fs::remove_all(output_path) != 0)
          SDPB_PRINT_WARNING("Output path ", output_path,
                        " exists and will be overwritten.");

        fs::create_directories(temp_dir);
      }

    // All ranks should wait until root clears the directories before writing.
    Scoped_Timer mpi_barrier_timer(timers, "mpi_barrier");
    El::mpi::Barrier();
  }

  std::vector<PVM_Info> pmp_info_blocks;
  {
    Scoped_Timer synchronize_pmp_info_timer(timers, "synchronize_pmp_info");
    pmp_info_blocks = synchronize_pmp_info_blocks(PMP_Info(pmp));
  }

  // We use size_t rather than std::streamsize because MPI treats
  // std::streamsize as an MPI_LONG_INT and then can not MPI_Reduce
  // over it.
  std::vector<size_t> block_info_sizes(sdp.num_blocks, 0);
  std::vector<size_t> block_data_sizes(sdp.num_blocks, 0);

  {
    Scoped_Timer block_files_timer(timers, "block_files");
    for(auto &group : sdp.dual_constraint_groups)
      {
        size_t width = group.constraint_matrix.Width();
        size_t dual_objective_size = sdp.dual_objective_b.size();
        SDPB_ASSERT_EQUAL(width, dual_objective_size);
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
          const auto block_data_path = get_block_data_path(
            temp_dir, group.block_index, block_file_format);
          block_data_sizes.at(group.block_index) = write_data_and_count_bytes(
            block_data_path,
            [&](std::ostream &os) {
              write_block_data(os, group, block_file_format);
            },
            zip, block_file_format == Block_File_Format::bin);
        }
      }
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
            SDPB_ASSERT_EQUAL(block_info_sizes.at(block_index),
                         block_info_sizes_max.at(block_index), "block_",
                         block_index,
                         " has been processed by more than one rank!");
            SDPB_ASSERT(block_info_sizes.at(block_index) != 0, "block_info_",
                   block_index, " size is zero");
            SDPB_ASSERT(block_data_sizes.at(block_index) != 0, "block_data_",
                   block_index, " size is zero");
          }
      }
  }
  if(verbosity >= Verbosity::debug)
    {
      print_matrix_sizes(rank, sdp.dual_objective_b,
                         sdp.dual_constraint_groups);
    }
  if(rank == 0)
    {
      // write control.json and objectives.json
      size_t num_control_bytes = write_data_and_count_bytes(
        get_control_path(temp_dir),
        [&](std::ostream &os) {
          write_control_json(os, sdp.num_blocks, sdp.command_arguments,
                             make_problem_record(sdp, pmp_info_blocks));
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
        [&](std::ostream &os) { write_pmp_info_json(os, pmp_info_blocks); },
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
                              block_info_sizes, block_data_sizes, timers);
          fs::rename(temp_dir, output_path);
        }
    }
}
}

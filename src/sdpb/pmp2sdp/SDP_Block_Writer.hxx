#pragma once

#include "Matrix_Sizes.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "Reused_SDP.hxx"
#include "SDP_Files.hxx"
#include "sdpb/pmp/PMP_Info.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <filesystem>
#include <functional>
#include <optional>
#include <vector>

namespace Sdpb
{
// An empty temporary directory beside the destination. Construction is
// collective. The previous SDP stays in place until finish().
class Prepared_Output
{
public:
  Prepared_Output(const std::filesystem::path &output, Timers &timers);
  Prepared_Output(const Prepared_Output &) = delete;
  Prepared_Output(Prepared_Output &&) = default;

private:
  friend class SDP_Block_Writer;
  std::filesystem::path output_path, temp_dir;
};

// Writes an SDP block by block, so that a block can be freed before the next
// one is converted. The files are written to a temporary directory, and moved
// to a zip archive in it if there is to be one. The last step gives the
// directory or the archive the name of the output: a write that is stopped
// before leaves the previous SDP in place.
class SDP_Block_Writer
{
public:
  // Writes other files of the SDP to the directory it is given
  using Extra_Files = std::function<void(const std::filesystem::path &sdp)>;

  // The paths that preparation and finish() can replace
  [[nodiscard]] static std::vector<std::filesystem::path>
  cleared_paths(const std::filesystem::path &output_path);

  // precision: of the numbers in the blocks, in bits.
  // The blocks of reuse, if there are any, are taken from the old SDP.
  // Refers to timers and reuse, which must outlive this.
  SDP_Block_Writer(Prepared_Output output, size_t num_blocks,
                   Block_File_Format format, bool zip, mp_bitcnt_t precision,
                   Timers &timers, const Reused_SDP *reuse = nullptr);

  // Any rank, for each block that is not reused once
  void write_block(const Dual_Constraint_Group &group);

  // Collective, after the last block. sdp: its blocks are not used.
  // pvm_infos: for the blocks that this rank wrote.
  // Rank 0 calls extra_files, which cannot be used with zip.
  void finish(const Output_SDP &sdp, const std::vector<PVM_Info> &pvm_infos,
              Verbosity verbosity, const Extra_Files &extra_files = {});

private:
  std::filesystem::path output_path, temp_dir;
  size_t num_blocks;
  Block_File_Format format;
  bool zip;
  mp_bitcnt_t precision;
  Timers &timers;
  const Reused_SDP *reuse;
  SDP_File_Sizes file_sizes;
  Matrix_Sizes matrix_sizes;

  // Rank 0
  std::vector<bool> link_reused_blocks();
  void reduce_block_file_sizes(const std::vector<bool> &is_linked);
  void write_json_files(const Output_SDP &sdp,
                        const std::vector<PVM_Info> &pvm_infos);
  void check_directory(const std::vector<bool> &is_linked);
};
}

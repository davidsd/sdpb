#pragma once

#include "Block_File_Format.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "Reuse_SDP.hxx"
#include "pmp/PMP_Info.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <optional>

void write_sdp(const std::filesystem::path &output_path, const Output_SDP &sdp,
               const Polynomial_Matrix_Program &pmp,
               Block_File_Format block_file_format, bool zip, Timers &timers,
               Verbosity verbosity, const Reused_SDP *reuse = nullptr);

// the SDP's files block by block. The constructor (collective) clears
// the output paths and makes the temporary directory; write_block (local)
// writes one block's block_info and block_data files there, so that a block
// can be freed as soon as it is converted; finish (collective) links reused
// blocks, writes control.json, objectives.json, pmp_info.json and
// normalization.json, checks the directory and renames (or zips) it.
// write_sdp is these three on a converted Output_SDP; the files are the same.
class SDP_Block_Writer
{
public:
  // normalization and objective_length (the length of b, i.e. N): the
  // SDP's, for the --reuseSdp check made before anything is written
  SDP_Block_Writer(
    const std::filesystem::path &output_path, size_t num_blocks,
    Block_File_Format block_file_format, bool zip, Timers &timers,
    const Reused_SDP *reuse,
    const std::optional<std::vector<El::BigFloat>> &normalization,
    size_t objective_length, bool output_paths_cleared = false);
  // Rank 0 clears the output path and makes its temporary directory,
  // and every rank waits for it. A streaming call does this before it reads
  // the PMP (output_paths_cleared above), so that no global barrier stands
  // between a rank's reading and its conversion.
  static void clear_output_paths(const std::filesystem::path &output_path,
                                 Timers &timers);
  void write_block(const Dual_Constraint_Group &group);
  // pvm_infos: this rank's blocks of the PMP (PMP_Info(pmp).blocks), with the
  // sample points as written
  void finish(const Output_SDP &sdp, const std::vector<PVM_Info> &pvm_infos,
              Verbosity verbosity);

private:
  std::filesystem::path output_path, temp_dir;
  size_t num_blocks;
  Block_File_Format block_file_format;
  bool zip;
  Timers &timers;
  const Reused_SDP *reuse;
  size_t objective_length;
  std::vector<size_t> block_info_sizes, block_data_sizes;
  // print_matrix_sizes: this rank's P, entries of B and of the bilinear
  // bases, and the solver's block sizes
  size_t my_P = 0, my_constraint_matrix_elements = 0,
         my_bilinear_bases_elements = 0,
         my_bilinear_pairing_block_elements = 0, my_psd_elements = 0,
         my_schur_elements = 0;
};

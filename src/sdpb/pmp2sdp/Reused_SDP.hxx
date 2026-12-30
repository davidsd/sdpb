#pragma once

#include "Dual_Constraint_Group/scale_degree_0_blocks.hxx"
#include "Pmp2sdp_Parameters.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Sdpb
{
struct Basis_Change;
struct Output_SDP;
struct Polynomial_Matrix_Program;

// An SDP directory whose blocks are used again (pmp2sdp --reuseSdp).
//
// The caller names the new and changed inputs. Each remaining input must
// appear in the old SDP's pmp_info.json: its matrices are not read, and the
// files of its blocks are linked, or copied, from the old SDP under their new
// indices. Its entries of pmp_info.json are copied as text but for the index.
//
// Whatever else a block depends on must be the same in both SDPs, and is
// checked: the settings of pmp2sdp, the normalization, the length of the
// objective and the number of matrices of a reused input. That the matrices
// of a reused input did not change is not checked: inputs are compared by
// their paths only.
struct Reused_SDP
{
  std::filesystem::path old_sdp;
  // For each new block its old index, if it is reused
  std::vector<std::optional<size_t>> new_to_old;
  // From the old control.json. The constructor checks that it is there
  std::optional<Problem_Record> old_problem;

  // Reads parameters.reuse_sdp, and checks that it was written with the same
  // settings as the new SDP will be. Collective.
  explicit Reused_SDP(const Pmp2sdp_Parameters &parameters);

  // Adds what the linked blocks lost to cancellation in the change of basis
  void complete_basis_change(Basis_Change &basis_change) const;
  [[nodiscard]] bool has_encoding_scaling_factors(size_t index) const;
  [[nodiscard]] bool has_working_basis() const
  {
    return !old_block_digits_lost.empty();
  }

  // The number of matrices of an input that is reused
  [[nodiscard]] std::optional<size_t>
  num_matrices(const std::filesystem::path &input) const;

  // Match the read program to the old blocks and check any supplied points.
  void set_new_block_mapping(const Polynomial_Matrix_Program &pmp,
                             const Pmp2sdp_Parameters &parameters);
  // normalization, eliminated_component: as they will be written. Rank 0 reads
  // the old files.
  void check_normalization_and_objective(
    const std::string &normalization_hash,
    const std::optional<std::vector<BigFloat>> &normalization,
    size_t eliminated_component, size_t objective_length) const;

  // The entry of a block in pmp_info.json, with its new index. Rank 0.
  [[nodiscard]] std::string
  renumbered_pmp_info_entry(size_t old_index, size_t new_index) const;

  // With --encodingPoints poleQuadrature: what the reused blocks add to
  // the new SDP's Encoding_Scale, by their new indices
  [[nodiscard]] Encoding_Scale reused_encoding_scale() const;
  // The reused blocks of degree 0 keep the old SDP's scale: checks that the
  // new SDP's rule gives them the same
  void check_degree_0_exponents(const Encoding_Scale &new_scale) const;
  // Sets the reused blocks' elements to those of the old SDP
  void copy_initial_scale_log2(std::vector<int64_t> &initial_scale_log2) const;

private:
  // Rank 0: the text of each entry of the old pmp_info.json
  std::vector<std::string> pmp_info_entries;
  std::map<std::filesystem::path, std::vector<size_t>> old_blocks_by_input;
  // From the old control.json
  std::string old_normalization_hash;
  std::vector<int64_t> old_initial_scale_log2;
  std::vector<double> old_block_digits_lost;
  std::vector<bool> old_has_factors;
  std::optional<Encoding_Scale> old_encoding_scale;

  [[nodiscard]] size_t num_reused_blocks() const;

  void read_control_json(const std::string &text,
                         const Pmp2sdp_Parameters &parameters);
  void read_pmp_info_json(const std::string &text);
};

// The parameters of the new SDP: if the old one has a working basis, it takes
// that
[[nodiscard]] Pmp2sdp_Parameters
with_basis_of(const Reused_SDP &reuse, Pmp2sdp_Parameters parameters);
}

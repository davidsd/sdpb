#pragma once

#include "read_normalization.hxx"
#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <rapidjson/document.h>

#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <vector>

namespace Sdpb
{
// pmp2sdp can write the SDP in another basis of the functional than the
// program is given in, so that Q is close to the identity at the first
// iteration (pmp2sdp --workingBasisPrecision):
// - The original basis is that of pmp2sdp's input.
// - The working basis is that of the SDP. All vectors and matrices of the
//   solver, and its checkpoints, refer to it.
// to_original_basis() applies the matrix T between them, z = T z_working, to
// y at the end. save_checkpoint_in_original_basis() writes the whole state for
// the program as it was given.
struct SDP_Working_Basis
{
  // The columns of T
  std::filesystem::path matrix_file;
  // The bits that were used to make T
  mp_bitcnt_t precision;
  // The input's normalization, and the component that y leaves out
  SDP_Normalization original_normalization;

  // For each block, the factors by which pmp2sdp multiplied the weights of its
  // sample points. A block without any is unchanged. None if the SDP doesn't
  // say which ones were changed, as an older one: then its states can't be
  // written in the original basis.
  using Encoding_Scaling_Factors = std::vector<std::vector<BigFloat>>;
  std::optional<Encoding_Scaling_Factors> encoding_scaling_factors;

  bool normalization_omitted = false;

  // Identifies the serialized matrix in the problem record, where present.
  std::string matrix_hash{};
  [[nodiscard]] std::ifstream open_matrix() const;

  // Only for repeated solves, on rank 0. Keep T exact: the precision
  // needed to sum a row depends on the functional of each solve.
  struct Entry
  {
    size_t column;
    mpz_class mantissa;
    int exponent;
  };
  using Rows = std::vector<std::vector<Entry>>;
  std::optional<Rows> cached_matrix{};
};

// Reads the folder frame/ of the SDP. None if there is no such folder: then
// the SDP is written in the original basis. control: of control.json.
std::optional<SDP_Working_Basis>
read_sdp_working_basis(const std::filesystem::path &sdp_path,
                       const rapidjson::Value &control,
                       const Block_Info &block_info);
}

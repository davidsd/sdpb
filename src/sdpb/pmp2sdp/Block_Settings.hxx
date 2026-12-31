#pragma once

#include "Block_File_Format.hxx"
#include "sdpb/sdpb_util/Encoding_Points_Rule.hxx"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>

namespace Sdpb
{
struct Pmp2sdp_Parameters;

// The options of pmp2sdp on which the files of an SDP's blocks depend. They
// are written to control.json as "settings", so that --reuseSdp can tell
// whether the blocks can be used for another SDP. The names of the options
// and what they mean are in Pmp2sdp_Parameters.
struct Block_Settings
{
  int64_t precision = 0;
  std::optional<int64_t> pmp_precision;
  int64_t max_num_poles = -1;
  Block_File_Format output_format = Block_File_Format::bin;

  Encoding_Points_Rule encoding_points = Encoding_Points_Rule::samplePoints;
  // The next two only if the points are encoding points. The file, only for
  // the rule 'file', is an absolute path.
  std::optional<std::string> encoding_points_file;
  std::optional<int64_t> encoding_extra_precision;

  // Only if there is a working basis
  std::optional<int64_t> working_basis_extra_precision;

  [[nodiscard]] bool has_working_basis() const
  {
    return working_basis_extra_precision.has_value();
  }

  Block_Settings() = default;
  explicit Block_Settings(const Pmp2sdp_Parameters &parameters);
};

[[nodiscard]] std::string to_json(const Block_Settings &settings);

// The member "settings" of a control.json with this text. None if it is
// missing, as in files of earlier versions. Throws if it can't be read.
[[nodiscard]] std::optional<Block_Settings>
read_block_settings(const std::string &control_json);

// Throws if blocks written with the old settings can't be used in an SDP that
// is written with the new ones.
void check_same_settings(const Block_Settings &old_settings,
                         const Block_Settings &settings);
}

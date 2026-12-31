#include "sdpb/sdpb_util/BuildString.hxx"
#include "SDP_Files.hxx"

#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

fs::path control_path(const fs::path &sdp)
{
  return sdp / "control.json";
}
fs::path objectives_path(const fs::path &sdp)
{
  return sdp / "objectives.json";
}
fs::path pmp_info_path(const fs::path &sdp)
{
  return sdp / "pmp_info.json";
}
fs::path normalization_path(const fs::path &sdp)
{
  return sdp / "normalization.json";
}
fs::path block_info_path(const fs::path &sdp, const size_t block_index)
{
  return sdp / BuildString("block_info_", block_index, ".json");
}
fs::path block_data_path(const fs::path &sdp, const size_t block_index,
                         const Block_File_Format format)
{
  return sdp / BuildString("block_data_", block_index, ".", format);
}
}

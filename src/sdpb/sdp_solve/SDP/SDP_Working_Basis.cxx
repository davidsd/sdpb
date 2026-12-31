#include "SDP_Working_Basis.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <fstream>

namespace Sdpb
{
namespace fs = std::filesystem;

std::ifstream SDP_Working_Basis::open_matrix() const
{
  std::ifstream input(matrix_file, std::ios::binary);
  SDPB_ASSERT(input, "Cannot read ", matrix_file);
  if(!matrix_hash.empty())
    {
      SDPB_ASSERT(record_hash(input) == matrix_hash, "Wrong working basis in ",
                  matrix_file);
      input.clear();
      input.seekg(0);
      SDPB_ASSERT(input, "Cannot rewind ", matrix_file);
    }
  return input;
}

namespace
{
using Factors = SDP_Working_Basis::Encoding_Scaling_Factors;

// None if control.json has no list of the changed blocks, as in older SDPs.
// The list distinguishes unchanged measures from missing data.
// Require a complete file, including entries for the unchanged blocks.
std::optional<Factors>
read_factors(const fs::path &dir, const rapidjson::Value &control,
             const Block_Info &blocks)
{
  if(!control.HasMember("start_measure_blocks"))
    return std::nullopt;
  SDPB_ASSERT(control["start_measure_blocks"].IsArray(),
              "Invalid start_measure_blocks in ", dir / "control.json");
  const auto count = blocks.num_points.size();
  std::vector<bool> changed(count), seen(count);
  for(const auto &entry : control["start_measure_blocks"].GetArray())
    {
      SDPB_ASSERT(entry.IsUint64() && entry.GetUint64() < count
                    && !changed[entry.GetUint64()],
                  "Invalid start_measure_blocks in ", dir);
      changed[entry.GetUint64()] = true;
    }
  const auto path = dir / "pmp_info.json";
  const auto info = read_json_document(path);
  SDPB_ASSERT(info.IsArray() && info.Size() == count,
              "Incomplete block metadata in ", path);
  Factors factors(count);
  for(const auto &entry : info.GetArray())
    {
      SDPB_ASSERT(entry.IsObject() && entry.HasMember("index")
                    && entry["index"].IsUint64(),
                  "Invalid block in ", path);
      const size_t j = entry["index"].GetUint64();
      SDPB_ASSERT(j < count && !seen[j], "Invalid block index ", j);
      seen[j] = true;
      SDPB_ASSERT(changed[j] == entry.HasMember("startMeasureFactors"),
                  "Inconsistent startMeasureFactors for block ", j);
      if(!changed[j])
        continue;
      const auto &values = entry["startMeasureFactors"];
      SDPB_ASSERT(values.IsArray() && values.Size() == blocks.num_points.at(j),
                  "Wrong number of startMeasureFactors for block ", j);
      for(const auto &v : values.GetArray())
        {
          SDPB_ASSERT(v.IsString(), "Invalid factor for block ", j);
          factors[j].emplace_back(
            std::string(v.GetString(), v.GetStringLength()));
          SDPB_ASSERT(factors[j].back() > 0, "Nonpositive factor for block ",
                      j);
        }
    }
  return factors;
}
}

std::optional<SDP_Working_Basis>
read_sdp_working_basis(const fs::path &sdp_path,
                       const rapidjson::Value &control,
                       const Block_Info &block_info)
{
  const auto directory = sdp_path / "frame";
  if(!fs::is_directory(sdp_path) || !fs::exists(directory))
    {
      SDPB_ASSERT(!control.HasMember("start_measure_blocks"),
                  "Missing the folder of the working basis, ", directory);
      return std::nullopt;
    }
  const auto matrix_file = directory / "basis.txt",
             normalization_file = directory / "normalization.json",
             metadata_file = directory / "frame.json";
  SDPB_ASSERT(fs::is_regular_file(directory / "DONE")
                && fs::is_regular_file(matrix_file)
                && fs::is_regular_file(normalization_file)
                && !fs::exists(directory / "groups.txt")
                && !fs::exists(sdp_path / "isolated_rows.json"),
              "Incomplete or unsupported working basis in ", directory);

  const auto info = read_json_document(metadata_file);
  SDPB_ASSERT(info.IsObject() && info.HasMember("Q_precision")
                && info["Q_precision"].IsUint()
                && info["Q_precision"].GetUint() > 0,
              "Invalid Q_precision in ", metadata_file);

  const bool omitted = info.HasMember("normalization_omitted");
  SDPB_ASSERT(!omitted || info["normalization_omitted"].IsBool(),
              "Invalid normalization_omitted in ", metadata_file);
  std::ifstream normalization(normalization_file);
  return SDP_Working_Basis{matrix_file, info["Q_precision"].GetUint(),
                           read_normalization_stream(normalization),
                           read_factors(sdp_path, control, block_info),
                           omitted && info["normalization_omitted"].GetBool()};
}
}

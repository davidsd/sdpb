#include "SDP_Files.hxx"
#include "write_vector.hxx"

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/to_json_string.hxx"

#include <cmath>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

namespace Sdpb
{
namespace
{
// [[index, value], ...]
void write_block_log2(std::ostream &os, const Block_Log2 &values)
{
  os << "[";
  for(size_t i = 0; i < values.size(); ++i)
    {
      const auto &[index, value] = values[i];
      SDPB_ASSERT(std::isfinite(value), SDPB_DEBUG_STRING(index),
                  SDPB_DEBUG_STRING(value));
      os << (i == 0 ? "" : ", ") << "[" << index << ", " << value << "]";
    }
  os << "]";
}

std::string to_json(const Encoding_Scale &scale)
{
  std::ostringstream os;
  os.imbue(std::locale::classic());
  // Enough digits to read back the same numbers
  os.precision(std::numeric_limits<double>::max_digits10);
  os << "{\"median_log2\": " << scale.median_log2() << ", \"encoded\": ";
  write_block_log2(os, scale.encoded);
  os << ", \"degree_0\": ";
  write_block_log2(os, scale.degree_0);
  os << "}";
  return os.str();
}
}

void write_control_json(
  std::ostream &output_stream, const Output_SDP &sdp,
  const std::optional<std::vector<size_t>> &blocks_with_scaling_factors,
  const Problem_Record &problem)
{
  std::string command;
  for(const auto &argument : sdp.command_arguments)
    command += (command.empty() ? "" : " ") + argument;
  output_stream << "{\n  \"num_blocks\": " << sdp.num_blocks
                << ",\n  \"command\": " << to_json_string(command);
  if(sdp.settings.has_value())
    output_stream << ",\n  \"settings\": " << to_json(sdp.settings.value())
                  << ",\n  \"normalization_hash\": "
                  << to_json_string(sdp.normalization_hash);
  if(const auto &initial_scale_log2 = sdp.initial_scale_log2;
     !initial_scale_log2.empty())
    {
      output_stream << ",\n  \"initial_scale_log2\": [";
      for(size_t i = 0; i < initial_scale_log2.size(); ++i)
        output_stream << (i == 0 ? "" : ", ") << initial_scale_log2[i];
      output_stream << "]";
    }
  if(sdp.encoding_scale.has_value())
    output_stream << ",\n  \"encoding_scale\": "
                  << to_json(sdp.encoding_scale.value());
  if(blocks_with_scaling_factors.has_value())
    {
      output_stream << ",\n  ";
      write_vector(output_stream, blocks_with_scaling_factors.value(),
                   "start_measure_blocks");
    }
  output_stream << ",\n  \"problem\": " << to_json(problem);
  output_stream << "\n}\n";
}
}

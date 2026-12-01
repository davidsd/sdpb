#include <iostream>
#include <string>
#include <vector>
#include <cstdint>
#include "sdpb_util/ostream/set_stream_precision.hxx"

void output_escaped_string(std::ostream &os, const std::string &s)
{
  for(auto &c : s)
    {
      if(c == '"')
        {
          os << "\\\"\\";
        }
      else
        {
          os << c;
        }
    }
}

// initial_scale_log2 (if not empty) is written as an array of
// integers, one a block: SDPB's start scale (pmp2sdp's two-set encoding).
void write_control_json(std::ostream &output_stream, const size_t &num_blocks,
                        const std::vector<std::string> &command_arguments,
                        const std::vector<int64_t> &initial_scale_log2)
{
  set_stream_precision(output_stream);
  output_stream << "{\n  \"num_blocks\": " << num_blocks
                << ",\n  \"command\": \"";
  for(auto argument(command_arguments.begin());
      argument != command_arguments.end(); ++argument)
    {
      if(argument != command_arguments.begin())
        {
          output_stream << " ";
        }
      output_escaped_string(output_stream, *argument);
    }
  output_stream << "\"";
  if(!initial_scale_log2.empty())
    {
      output_stream << ",\n  \"initial_scale_log2\": [";
      for(size_t i = 0; i < initial_scale_log2.size(); ++i)
        output_stream << (i == 0 ? "" : ", ") << initial_scale_log2[i];
      output_stream << "]";
    }
  output_stream << "\n}\n";
}

void write_control_json(std::ostream &output_stream, const size_t &num_blocks,
                        const std::vector<std::string> &command_arguments)
{
  write_control_json(output_stream, num_blocks, command_arguments, {});
}

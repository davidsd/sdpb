#include <iostream>
#include <string>
#include <vector>
#include "sdpb/sdpb_util/json/to_json_string.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

namespace Sdpb
{
void write_control_json(std::ostream &output_stream, const size_t &num_blocks,
                        const std::vector<std::string> &command_arguments)

{
  set_stream_precision(output_stream);
  std::string command;
  for(const auto &argument : command_arguments)
    command += (command.empty() ? "" : " ") + argument;
  output_stream << "{\n  \"num_blocks\": " << num_blocks
                << ",\n  \"command\": " << to_json_string(command) << "\n}\n";
}
}

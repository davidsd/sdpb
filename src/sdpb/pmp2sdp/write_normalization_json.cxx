#include "SDP_Files.hxx"
#include "write_vector.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <iostream>

namespace Sdpb
{
void write_normalization_json(std::ostream &output_stream,
                              const std::vector<BigFloat> &normalization,
                              const std::optional<size_t> &eliminated_component)
{
  set_stream_precision(output_stream);
  output_stream << "{\n";
  write_vector(output_stream, normalization, "  ", "normalization");
  if(eliminated_component.has_value())
    output_stream << ",\n  \"eliminated\": " << eliminated_component.value();
  output_stream << "\n}\n";
}
}

#include "write_vector.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <El.hpp>
#include <iostream>

namespace Sdpb
{
void write_normalization_json(std::ostream &output_stream,
                              const std::vector<El::BigFloat> &normalization)
{
  set_stream_precision(output_stream);
  output_stream << "{\n";
  write_vector(output_stream, normalization, "  ", "normalization");
  output_stream << ",\n  \"eliminated\": "
                << max_normalization_index(normalization) << "\n}\n";
}
}

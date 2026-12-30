#pragma once

#include "PMP_Source.hxx"

namespace Sdpb
{
// Only the header. Vector parts have no matrix array.
std::optional<size_t> cbor_matrix_count(const std::filesystem::path &path);

// Read one part (docs/CBOR_parts.md), retaining only this rank's blocks.
PMP_Read_Result
read_cbor(const std::filesystem::path &path,
          const std::function<bool(size_t)> &should_parse_matrix);
}

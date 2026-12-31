#pragma once

#include "sdpb/sdpb_util/mpi.hxx"
#include "PMP_Source.hxx"

#include <filesystem>
#include <functional>

namespace Sdpb
{
// A PMP file in JSON (.json), CBOR (.cbor), Mathematica (.m) or XML (.xml).
// Each rank of the group parses the file and keeps the blocks it owns.
class File_PMP_Source final : public PMP_Source
{
public:
  // Throws if the extension is none of the above
  explicit File_PMP_Source(std::filesystem::path path);

  [[nodiscard]] std::string name() const override;
  // The file's size in bytes
  [[nodiscard]] size_t cost() const override;
  [[nodiscard]] std::optional<size_t> num_blocks_if_known() const override;
  PMP_Read_Result read(const mpi::Comm &comm) override;
  // Parses the file and skips every block
  PMP_Read_Result read_without_blocks() override;

private:
  PMP_Read_Result parse(
    const std::function<bool(size_t matrix_index)> &should_parse_matrix) const;

  std::filesystem::path path;
};
}

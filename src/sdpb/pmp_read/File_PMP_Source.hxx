#pragma once

#include "PMP_Source.hxx"

#include <filesystem>

namespace Sdpb
{
// A PMP file in JSON (.json), Mathematica (.m) or XML (.xml).
// Each rank of the group parses the file and keeps the blocks it owns.
class File_PMP_Source final : public PMP_Source
{
public:
  // Throws if the extension is none of the above
  explicit File_PMP_Source(std::filesystem::path path);

  [[nodiscard]] std::string name() const override;
  // The file's size in bytes
  [[nodiscard]] size_t cost() const override;
  PMP_Read_Result read(const PMP_Read_Context &context) override;

private:
  std::filesystem::path path;
};
}

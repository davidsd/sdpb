#include "File_PMP_Source.hxx"
#include "read_cbor.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "collect_files_on_all_ranks.hxx"
#include "pmp_read.hxx"

#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

PMP_Read_Result
read_json(const std::filesystem::path &input_path,
          const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_Read_Result read_mathematica(
  const std::filesystem::path &input_path,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_Read_Result
read_xml(const std::filesystem::path &input_file,
         const std::function<bool(size_t matrix_index)> &should_parse_matrix);

File_PMP_Source::File_PMP_Source(fs::path path) : path(std::move(path))
{
  const auto extension = this->path.extension();
  if(extension != ".json" && extension != ".cbor" && extension != ".m"
     && extension != ".xml")
    SDPB_RUNTIME_ERROR("Error when parsing ", this->path,
                       ": Expected .json, .cbor, .m, or .xml extension.");
}

std::string File_PMP_Source::name() const
{
  return path.string();
}

size_t File_PMP_Source::cost() const
{
  return fs::file_size(path);
}

std::optional<size_t> File_PMP_Source::num_blocks_if_known() const
{
  return path.extension() == ".cbor" ? cbor_matrix_count(path) : std::nullopt;
}

PMP_Read_Result File_PMP_Source::read(const mpi::Comm &comm)
{
  return parse([&comm](const size_t index) { return owns(comm, index); });
}

PMP_Read_Result File_PMP_Source::read_without_blocks()
{
  return parse([](const size_t) { return false; });
}

PMP_Read_Result File_PMP_Source::parse(
  const std::function<bool(size_t matrix_index)> &should_parse_matrix) const
{
  if(path.extension() == ".cbor")
    return read_cbor(path, should_parse_matrix);
  if(path.extension() == ".json")
    return read_json(path, should_parse_matrix);
  if(path.extension() == ".m")
    return read_mathematica(path, should_parse_matrix);
  return read_xml(path, should_parse_matrix);
}

std::vector<std::unique_ptr<PMP_Source>>
pmp_sources_from_files(const std::vector<fs::path> &input_files,
                       const PMP_Source_Factory &factory,
                       const std::function<void(const fs::path &)> &on_list)
{
  std::vector<std::unique_ptr<PMP_Source>> sources;
  for(const auto &file : collect_files_on_all_ranks(input_files, on_list))
    {
      std::unique_ptr<PMP_Source> source;
      if(factory)
        source = factory(file);
      if(source == nullptr)
        source = std::make_unique<File_PMP_Source>(file);
      sources.push_back(std::move(source));
    }
  return sources;
}
}

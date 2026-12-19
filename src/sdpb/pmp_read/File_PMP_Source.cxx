#include "File_PMP_Source.hxx"
#include "pmp_read.hxx"

#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

PMP_Read_Result
read_json(const std::filesystem::path &input_path, int64_t max_num_poles,
          bool should_parse_objective, bool should_parse_normalization,
          const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_Read_Result read_mathematica(
  const std::filesystem::path &input_path, int64_t max_num_poles,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_Read_Result
read_xml(const std::filesystem::path &input_file, int64_t max_num_poles,
         const std::function<bool(size_t matrix_index)> &should_parse_matrix);

File_PMP_Source::File_PMP_Source(fs::path path) : path(std::move(path))
{
  const auto extension = this->path.extension();
  if(extension != ".json" && extension != ".m" && extension != ".xml")
    SDPB_RUNTIME_ERROR("Error when parsing ", this->path,
                       ": Expected .json, .m, or .xml extension.");
}

std::string File_PMP_Source::name() const
{
  return path.string();
}

size_t File_PMP_Source::cost() const
{
  return fs::file_size(path);
}

PMP_Read_Result File_PMP_Source::read(const PMP_Read_Context &context)
{
  const auto should_parse_matrix
    = [&context](const size_t index) { return context.owns(index); };
  // One rank of the group is enough for the objective and normalization.
  // TODO: skip them on the other ranks
  // also in read_mathematica() and read_xml()
  const bool is_root = context.group.Rank() == 0;
  if(path.extension() == ".json")
    return read_json(path, context.max_num_poles, is_root, is_root,
                     should_parse_matrix);
  if(path.extension() == ".m")
    return read_mathematica(path, context.max_num_poles, should_parse_matrix);
  return read_xml(path, context.max_num_poles, should_parse_matrix);
}

std::vector<std::unique_ptr<PMP_Source>>
pmp_sources_from_files(const std::vector<fs::path> &input_files,
                       const PMP_Source_Factory &factory)
{
  std::vector<std::unique_ptr<PMP_Source>> sources;
  for(const auto &file : collect_files_expanding_nsv(input_files))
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

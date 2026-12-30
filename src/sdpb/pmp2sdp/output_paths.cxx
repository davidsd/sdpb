#include "output_paths.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "SDP_Block_Writer.hxx"
#include "pmp2sdp.hxx"
#include "working_basis/Basis_Change.hxx"
#include "sdpb/sdpb_util/Archive_Reader.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <regex>
#include <string>
#include <utility>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
std::vector<fs::path> cleared_paths(const Pmp2sdp_Parameters &parameters)
{
  auto result = SDP_Block_Writer::cleared_paths(parameters.output_path);
  // Lists are checked before we know whether a reused SDP has a working basis.
  if(parameters.has_working_basis() || !parameters.reuse_sdp.empty())
    result.push_back(temporary_basis_directory(parameters.output_path));
  return result;
}

fs::path strip_separator(fs::path path)
{
  while(path.has_parent_path() && path != path.root_path()
        && (!path.has_filename() || path.filename() == "."))
    path = path.parent_path();
  return path;
}

// Absolute first: weakly_canonical() leaves a path relative if its first
// directory doesn't exist
fs::path full_path(const fs::path &path)
{
  return strip_separator(fs::weakly_canonical(fs::absolute(path)));
}

// Whether pmp2sdp --zip can have written it: control.json is the first entry.
// Also true if the file was cut short after it.
bool is_sdp_zip(const fs::path &path)
{
  try
    {
      Archive_Reader reader(path);
      if(!reader.next_entry()
         || (archive_format(reader.ptr.get()) & ARCHIVE_FORMAT_BASE_MASK)
              != ARCHIVE_FORMAT_ZIP)
        return false;
      const char *const name = archive_entry_pathname(reader.entry_ptr);
      return name != nullptr && std::string(name) == "control.json";
    }
  catch(const std::exception &)
    {
      // Not an archive
      return false;
    }
}

// Whether pmp2sdp writes files with this name to an SDP, to its directory
// frame/, or to a temporary directory
bool is_sdp_file_name(const std::string &name)
{
  static const std::regex sdp_file_name(
    "(control|objectives|pmp_info|normalization|block_info_[0-9]+)\\.json"
    "|block_data_[0-9]+\\.(json|bin)"
    "|basis\\.txt|frame\\.json|DONE|sdp\\.zip");
  return std::regex_match(name, sdp_file_name);
}

// The directory has to be an SDP, or a part of one: a run that was stopped while
// it wrote the blocks, or while it removed an old SDP, leaves files without
// control.json. Then their names have to tell where they come from.
void check_directory_can_be_replaced(const fs::path &directory)
{
  if(fs::is_regular_file(directory / "control.json"))
    return;
  for(const auto &entry : fs::recursive_directory_iterator(directory))
    SDPB_ASSERT(entry.is_directory()
                  ? entry.path() == directory / "frame"
                  : is_sdp_file_name(entry.path().filename().string()),
                "The output would replace ", directory,
                ", which is not an SDP: it has no control.json, and pmp2sdp "
                "did not write ",
                entry.path(), ". Choose another output path.");
}
}

fs::path without_trailing_separator(fs::path path)
{
  path = strip_separator(std::move(path));
  SDPB_ASSERT(path.filename() != "..", "The output path ", path,
              " ends with '..': give the directory's own name");
  return path;
}

bool is_inside(const fs::path &path, const fs::path &directory)
{
  const auto a = full_path(directory), b = full_path(path);
  return std::mismatch(a.begin(), a.end(), b.begin(), b.end()).first
         == a.end();
}

fs::path path_beside(const fs::path &output_path, const std::string &suffix)
{
  return strip_separator(output_path).string() + suffix;
}

void check_can_be_replaced(const fs::path &path)
{
  SDPB_ASSERT(!path.empty(), "The output path is empty");
  SDPB_ASSERT(!is_inside(fs::current_path(), path),
              "The output would replace ", path,
              ", which contains the current directory ", fs::current_path(),
              ". Choose another output path.");
  // While "new" doesn't exist, the system finds nothing at "new/../sdp"
  const auto found = full_path(path);
  if(fs::is_directory(found))
    check_directory_can_be_replaced(found);
  else
    SDPB_ASSERT(!fs::exists(found) || fs::is_empty(found) || is_sdp_zip(found),
                "The output would replace the file ", path,
                ", which is not an SDP written by pmp2sdp --zip. "
                "Choose another output path.");
}

std::uintmax_t remove_output(const fs::path &path)
{
  check_can_be_replaced(path);
  // First the parent, see check_can_be_replaced()
  if(path.has_parent_path())
    fs::create_directories(path.parent_path());
  return fs::remove_all(path);
}

void check_input_outlives_output(const fs::path &input,
                                 const Pmp2sdp_Parameters &parameters)
{
  for(const auto &cleared : cleared_paths(parameters))
    SDPB_ASSERT(!is_inside(input, cleared), "The output ",
                parameters.output_path, " would overwrite an input: ", input);
}

void check_inputs_outlive_output(
  const std::vector<std::unique_ptr<PMP_Source>> &sources,
  const Pmp2sdp_Parameters &parameters)
{
  if(mpi::Rank() != 0)
    return;
  for(const auto &source : sources)
    check_input_outlives_output(source->name(), parameters);
  const auto check_donor = [&](const fs::path &donor) {
    check_input_outlives_output(donor, parameters);
    for(const auto &cleared : cleared_paths(parameters))
      SDPB_ASSERT(!is_inside(cleared, donor),
                  "The output would overwrite part of the donor ", donor);
  };
  if(!parameters.encoding_points_file.empty())
    check_input_outlives_output(parameters.encoding_points_file, parameters);
  if(!parameters.reuse_sdp.empty())
    check_donor(parameters.reuse_sdp);
  if(const auto *other
     = std::get_if<Working_Basis_Of_SDP>(&parameters.working_basis))
    check_donor(other->sdp);
  // Last: that an input would be lost is the more useful message
  for(const auto &cleared : cleared_paths(parameters))
    check_can_be_replaced(cleared);
}
}

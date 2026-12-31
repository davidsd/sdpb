#include "output_paths.hxx"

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
// Absolute first: weakly_canonical() leaves a path relative if its first
// directory doesn't exist
fs::path full_path(const fs::path &path)
{
  return without_trailing_separator(fs::weakly_canonical(fs::absolute(path)));
}

// Whether path is the directory, or in it
bool is_inside(const fs::path &path, const fs::path &directory)
{
  const auto a = full_path(directory), b = full_path(path);
  return std::mismatch(a.begin(), a.end(), b.begin(), b.end()).first
         == a.end();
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

// Whether write_sdp() writes files with this name
bool is_sdp_file_name(const std::string &name)
{
  static const std::regex sdp_file_name(
    "(control|objectives|pmp_info|normalization|block_info_[0-9]+)\\.json"
    "|block_data_[0-9]+\\.(json|bin)");
  return std::regex_match(name, sdp_file_name);
}

// The directory has to be an SDP, or a part of one: a run that was stopped while
// it wrote the blocks, or while it removed an old SDP, leaves files without
// control.json. Then their names have to tell where they come from.
void check_directory_can_be_replaced(const fs::path &directory)
{
  if(fs::is_regular_file(directory / "control.json"))
    return;
  for(const auto &entry : fs::directory_iterator(directory))
    SDPB_ASSERT(!entry.is_directory()
                  && is_sdp_file_name(entry.path().filename().string()),
                "The output would replace ", directory,
                ", which is not an SDP: it has no control.json, and pmp2sdp "
                "did not write ",
                entry.path(), ". Choose another output path.");
}

void check_is_outside_current_directory(const fs::path &path)
{
  SDPB_ASSERT(!is_inside(fs::current_path(), path),
              "The output would replace ", path,
              ", which contains the current directory ", fs::current_path(),
              ". Choose another output path.");
}
}

fs::path without_trailing_separator(fs::path path)
{
  while(path.has_parent_path() && path != path.root_path()
        && (!path.has_filename() || path.filename() == "."))
    path = path.parent_path();
  return path;
}

fs::path temporary_directory(const fs::path &output_path)
{
  return without_trailing_separator(output_path).string() + "_temp";
}

void check_output_can_be_replaced(const fs::path &output)
{
  SDPB_ASSERT(!output.empty(), "The output path is empty");
  // The system finds no file under the name "file/"
  const fs::path output_path = without_trailing_separator(output);
  SDPB_ASSERT(output_path.filename() != "..", "The output path ", output_path,
              " ends with '..': give the directory's own name");
  check_is_outside_current_directory(output_path);
  if(fs::is_directory(output_path))
    check_directory_can_be_replaced(output_path);
  else
    SDPB_ASSERT(!fs::exists(output_path) || fs::is_empty(output_path)
                  || is_sdp_zip(output_path),
                "The output would replace the file ", output_path,
                ", which is not an SDP written by pmp2sdp --zip. "
                "Choose another output path.");

  const auto temp_dir = temporary_directory(output_path);
  check_is_outside_current_directory(temp_dir);
  if(!fs::exists(temp_dir))
    return;
  SDPB_ASSERT(fs::is_directory(temp_dir), "The output needs the directory ",
              temp_dir, ", but there is a file with this name. ",
              "Choose another output path.");
  check_directory_can_be_replaced(temp_dir);
}
}

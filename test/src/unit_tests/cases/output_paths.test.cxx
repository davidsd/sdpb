#include "sdpb/pmp2sdp/output_paths.hxx"
#include "sdpb/pmp2sdp/Archive_Writer.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <boost/noncopyable.hpp>
#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

namespace Sdpb
{
namespace fs = std::filesystem;
using Catch::Matchers::ContainsSubstring;

namespace
{
// A new directory for this process, removed at the end
struct Scratch : boost::noncopyable
{
  const fs::path path = fs::temp_directory_path()
                        / ("sdpb-output-paths-" + std::to_string(getpid()));
  Scratch() { REQUIRE(fs::create_directory(path)); }
  ~Scratch()
  {
    std::error_code ignored;
    fs::remove_all(path, ignored);
  }
};

void write_file(const fs::path &path)
{
  fs::create_directories(path.parent_path());
  std::ofstream(path) << "some data";
}

void write_zip(const fs::path &path, const std::vector<std::string> &names)
{
  const std::string text = "some data";
  Archive_Writer writer(path);
  for(const auto &name : names)
    {
      std::istringstream is(text);
      writer.write_entry(Archive_Entry(name, text.size()), is);
    }
}

void write_tar(const fs::path &path, const std::string &name)
{
  const std::unique_ptr<archive, int (*)(archive *)> tar(archive_write_new(),
                                                         archive_write_free);
  REQUIRE(archive_write_set_format_ustar(tar.get()) == ARCHIVE_OK);
  REQUIRE(archive_write_open_filename(tar.get(), path.c_str()) == ARCHIVE_OK);
  const Archive_Entry entry(name, 0);
  REQUIRE(archive_write_header(tar.get(), entry.entry_ptr.get())
          == ARCHIVE_OK);
}
}

// Paths outside the scratch directory are only given to check_can_be_replaced(),
// which removes nothing
TEST_CASE("what pmp2sdp may replace")
{
  const Scratch scratch;
  const auto current = fs::current_path();
  const auto output = scratch.path / "sdp";

  SECTION("not the current directory, nor one that contains it")
  {
    const fs::path path
      = GENERATE_COPY(fs::path("."), fs::path("./"), fs::path(".."),
                      fs::path("no_such_directory/.."), current, current / "",
                      current.parent_path(), current.root_path());
    CAPTURE(path);
    REQUIRE_THROWS_WITH(check_can_be_replaced(path),
                        ContainsSubstring("contains the current directory"));
  }
  SECTION("not a link to it")
  {
    fs::create_directory_symlink(current, output);
    REQUIRE_THROWS_WITH(check_can_be_replaced(output),
                        ContainsSubstring("contains the current directory"));
  }
  SECTION("not an empty path")
  {
    REQUIRE_THROWS(check_can_be_replaced(""));
  }
  SECTION("a new or an empty one")
  {
    REQUIRE_NOTHROW(check_can_be_replaced(output));
    REQUIRE_NOTHROW(check_can_be_replaced(output / "a/b"));
    REQUIRE_NOTHROW(
      check_can_be_replaced(current.string() + "_no_such_directory"));
    fs::create_directory(output);
    REQUIRE_NOTHROW(check_can_be_replaced(output));
    std::ofstream(scratch.path / "empty file");
    REQUIRE_NOTHROW(check_can_be_replaced(scratch.path / "empty file"));
  }
  SECTION("of the directories with files, only an SDP or a part of one")
  {
    for(const auto name :
        {"objectives.json", "normalization.json", "pmp_info.json",
         "block_info_12.json", "block_data_0.json", "block_data_3.bin",
         "frame/basis.txt", "frame/frame.json", "frame/normalization.json",
         "frame/DONE", "sdp.zip"})
      write_file(output / name);
    REQUIRE_NOTHROW(check_can_be_replaced(output));

    const std::string other_file
      = GENERATE("notes.txt", "my_control.json", "control.json/notes.txt",
                 "block_data_1.json/notes.txt", "frame/notes.txt",
                 "frame/frame/basis.txt", "other/basis.txt");
    CAPTURE(other_file);
    write_file(output / other_file);
    REQUIRE_THROWS_WITH(check_can_be_replaced(output),
                        ContainsSubstring("pmp2sdp did not write"));
  }
  SECTION("what is beyond a directory that doesn't exist yet")
  {
    const auto beyond = scratch.path / "new/../sdp";
    write_file(output / "notes.txt");
    REQUIRE_THROWS_WITH(remove_output(beyond),
                        ContainsSubstring("pmp2sdp did not write"));
    REQUIRE(fs::exists(output / "notes.txt"));
    REQUIRE_FALSE(fs::exists(scratch.path / "new"));
    write_file(output / "control.json");
    REQUIRE(remove_output(beyond) == 3);
    REQUIRE_FALSE(fs::exists(output));
  }
  SECTION("an SDP with other files")
  {
    write_file(output / "control.json");
    write_file(output / "notes.txt");
    REQUIRE_NOTHROW(check_can_be_replaced(output));
  }
  SECTION("of the files, only a zip that pmp2sdp can have written")
  {
    write_file(output);
    REQUIRE_THROWS_WITH(check_can_be_replaced(output),
                        ContainsSubstring("not an SDP"));
    write_zip(output, {"photos.json", "control.json"});
    REQUIRE_THROWS_WITH(check_can_be_replaced(output),
                        ContainsSubstring("not an SDP"));
    write_tar(output, "control.json");
    REQUIRE_THROWS_WITH(check_can_be_replaced(output),
                        ContainsSubstring("not an SDP"));
    write_zip(output, {"control.json", "objectives.json"});
    REQUIRE_NOTHROW(check_can_be_replaced(output));
  }
}

TEST_CASE("the output path without a separator at its end")
{
  for(const std::string end : {"", "/", "//", "/.", "/./", "/././"})
    {
      CAPTURE(end);
      REQUIRE(without_trailing_separator("a/sdp" + end) == "a/sdp");
      REQUIRE(without_trailing_separator("sdp" + end) == "sdp");
      REQUIRE_THROWS(without_trailing_separator("a/.." + end));
    }
  REQUIRE(without_trailing_separator("/") == "/");
  REQUIRE(without_trailing_separator(".") == ".");
}

TEST_CASE("names of temporary directories")
{
  // A directory in the output would be removed with it
  REQUIRE(path_beside("a/sdp", "_temp") == "a/sdp_temp");
  REQUIRE(path_beside("a/sdp/", "_temp") == "a/sdp_temp");
  REQUIRE(path_beside("a/sdp//", "_temp") == "a/sdp_temp");
  REQUIRE(path_beside("a/sdp/.", "_temp") == "a/sdp_temp");
  REQUIRE(path_beside("sdp/", ".frame-work") == "sdp.frame-work");
}

TEST_CASE("is_inside")
{
  const std::string end = GENERATE("", "/");
  REQUIRE(is_inside("a/b", "a" + end));
  REQUIRE(is_inside("a/b/../c" + end, "a" + end));
  REQUIRE(is_inside("a", "a" + end));
  REQUIRE(is_inside("a/", "a" + end));
  REQUIRE_FALSE(is_inside("a", "a/b" + end));
  REQUIRE_FALSE(is_inside("a_temp/b", "a" + end));
  REQUIRE_FALSE(is_inside("a/../b", "a" + end));
}
}

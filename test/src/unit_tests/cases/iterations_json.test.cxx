#include "sdpb/sdp_solve/SDP_Solver/run/iterations_json.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <unistd.h>

#include <fstream>
#include <iterator>

namespace fs = std::filesystem;
using namespace Sdpb;

namespace
{
std::string read_file(const fs::path &path)
{
  std::ifstream is(path);
  return {std::istreambuf_iterator<char>(is), {}};
}
}

TEST_CASE("An old iterations.json and c_minus_By are moved", "[sdp_solve]")
{
  // An empty path means that no file is written
  open_iterations_json("", Verbosity::none);
  close_iterations_json("");

  // Only rank 0 uses the folder
  const auto out = fs::temp_directory_path()
                   / ("sdpb_iterations_json_" + std::to_string(getpid()));
  const auto path = out / "iterations.json";
  if(mpi::Rank() == 0)
    {
      fs::create_directories(out / "c_minus_By");
      std::ofstream(out / "c_minus_By" / "c_minus_By.json") << "old y";
      std::ofstream(path) << "old run";
      std::ofstream(out / "iterations.0.json") << "older run";
    }

  open_iterations_json(path, Verbosity::none);
  close_iterations_json(path);

  if(mpi::Rank() == 0)
    {
      CHECK(read_file(path) == "[\n]");
      CHECK(read_file(out / "iterations.0.json") == "older run");
      CHECK(read_file(out / "iterations.1.json") == "old run");
      CHECK(read_file(out / "c_minus_By.1" / "c_minus_By.json") == "old y");
      CHECK_FALSE(fs::exists(out / "c_minus_By"));
      fs::remove_all(out);
    }
}

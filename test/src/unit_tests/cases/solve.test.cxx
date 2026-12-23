#include "sdpb/solve/solve.hxx"
#include "sdpb/pmp2sdp/Block_File_Format.hxx"
#include "sdpb/sdp_solve/SDP/read_block_data/Block_Data_Parse_Result.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "test_util/diff.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <El.hpp>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <chrono>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <unistd.h>

// solve(): the result in memory, which files it writes, and an SDP in memory.
// Works on any number of ranks (on one node); CTest runs it on 6. Reads
// test/data from the current directory, SDPB's source directory.
// Checks on one rank before a collective are CHECKs, not REQUIREs: a REQUIRE
// that fails on some ranks only would leave the others waiting.

namespace Sdpb
{
Block_Data_Parse_Result
parse_block_data(std::istream &block_stream, Block_File_Format format);

namespace fs = std::filesystem;
using Test_Util::REQUIRE_Equal::diff;

namespace
{
fs::path end_to_end_sdp(const std::string &name)
{
  return fs::absolute("test/data/end-to-end_tests") / name / "output/sdp";
}

// An empty directory for this run of the tests, the same on all ranks.
// Removed at the end.
class Temp_Directory
{
public:
  Temp_Directory()
  {
    int pid = getpid();
    El::mpi::Broadcast(pid, 0, El::mpi::COMM_WORLD);
    path = fs::temp_directory_path()
           / ("sdpb_unit_tests_solve_" + std::to_string(pid));
    if(El::mpi::Rank() == 0)
      {
        fs::remove_all(path);
        fs::create_directories(path);
      }
    El::mpi::Barrier();
  }
  Temp_Directory(const Temp_Directory &) = delete;
  Temp_Directory &operator=(const Temp_Directory &) = delete;
  ~Temp_Directory()
  {
    std::error_code error;
    El::mpi::Barrier();
    if(El::mpi::Rank() == 0)
      fs::remove_all(path, error);
  }

  fs::path path;
};

// Sets the current directory, and drops what is written to std::cout
class Scoped_Directory_Without_Output
{
public:
  explicit Scoped_Directory_Without_Output(const fs::path &path)
      : old_path(fs::current_path()), old_buffer(std::cout.rdbuf(&buffer))
  {
    fs::current_path(path);
  }
  Scoped_Directory_Without_Output(const Scoped_Directory_Without_Output &)
    = delete;
  Scoped_Directory_Without_Output &
  operator=(const Scoped_Directory_Without_Output &)
    = delete;
  ~Scoped_Directory_Without_Output()
  {
    std::cout.rdbuf(old_buffer);
    std::error_code error;
    fs::current_path(old_path, error);
  }

private:
  std::stringbuf buffer;
  fs::path old_path;
  std::streambuf *old_buffer;
};

SDPB_Parameters quiet_parameters()
{
  SDPB_Parameters parameters(Test_Util::environment());
  parameters.verbosity = Verbosity::none;
  parameters.solver.precision = Environment::precision().value();
  return parameters;
}

// The entries of y.txt, z.txt or x.txt, without the first line (the size)
std::vector<std::string> read_column(const fs::path &path)
{
  std::ifstream is(path);
  size_t height = 0, width = 0;
  is >> height >> width;
  std::vector<std::string> result{std::istream_iterator<std::string>(is),
                                  std::istream_iterator<std::string>()};
  CHECK(width == 1);
  CHECK(result.size() == height);
  return result;
}

// The decimals in the files are rounded to the precision
constexpr int file_precision = 740;

rapidjson::Document read_json(const fs::path &path)
{
  std::ifstream is(path);
  rapidjson::IStreamWrapper wrapper(is);
  rapidjson::Document document;
  document.ParseStream(wrapper);
  CAPTURE(path);
  CHECK(!document.HasParseError());
  return document;
}

std::vector<El::BigFloat> to_vector(const rapidjson::Value &array)
{
  std::vector<El::BigFloat> result;
  for(const auto &value : array.GetArray())
    result.emplace_back(value.GetString(), 10);
  return result;
}

// An SDP that pmp2sdp wrote as JSON, held in memory. The members can be
// changed to make it invalid.
class Memory_Source final : public SDP_Source
{
public:
  explicit Memory_Source(const fs::path &sdp_path)
  {
    const size_t num_blocks
      = read_json(sdp_path / "control.json")["num_blocks"].GetUint64();
    for(size_t i = 0; i < num_blocks; ++i)
      {
        const auto suffix = std::to_string(i) + ".json";
        const auto info = read_json(sdp_path / ("block_info_" + suffix));
        sizes.push_back(
          {info["dim"].GetUint64(), info["num_points"].GetUint64()});
        std::ifstream is(sdp_path / ("block_data_" + suffix));
        auto parsed = parse_block_data(is, Block_File_Format::json);
        SDP_Block block;
        block.B = parsed.B;
        block.c = parsed.c;
        block.bilinear_bases[0] = parsed.bilinear_bases_even;
        block.bilinear_bases[1] = parsed.bilinear_bases_odd;
        blocks.push_back(block);
      }
    const auto objectives = read_json(sdp_path / "objectives.json");
    sdp_objective.constant
      = El::BigFloat(objectives["constant"].GetString(), 10);
    sdp_objective.b = to_vector(objectives["b"]);
    if(fs::exists(sdp_path / "normalization.json"))
      sdp_objective.normalization = to_vector(
        read_json(sdp_path / "normalization.json")["normalization"]);
  }

  [[nodiscard]] std::vector<SDP_Block_Size> block_sizes() const override
  {
    return sizes;
  }
  [[nodiscard]] SDP_Objective objective() const override
  {
    return sdp_objective;
  }
  [[nodiscard]] SDP_Block
  read_block(const size_t i, const El::mpi::Comm &comm) const override
  {
    ++read_calls;
    // A collective over the group: hangs unless all its ranks are here
    El::mpi::Barrier(comm);
    if(comm.Rank() != 0)
      {
        // Must be ignored
        SDP_Block wrong;
        wrong.c.resize(1);
        return wrong;
      }
    return blocks.at(i);
  }

  std::vector<SDP_Block_Size> sizes;
  SDP_Objective sdp_objective;
  std::vector<SDP_Block> blocks;
  mutable size_t read_calls = 0;
};

// Two runs give the same bits on one rank only
int solution_precision()
{
  return El::mpi::Size() == 1 ? -1 : 500;
}

void check_equal(const Solution &a, const Solution &b)
{
  CHECK(a.terminate_reason == b.terminate_reason);
  CHECK(a.num_iterations == b.num_iterations);
  const int precision = solution_precision();
  DIFF_PREC(a.primal_objective, b.primal_objective, precision);
  DIFF_PREC(a.dual_objective, b.dual_objective, precision);
  DIFF_PREC(a.y, b.y, precision);
}

void check_column(const std::vector<El::BigFloat> &column,
                  const fs::path &path)
{
  CAPTURE(path);
  const auto entries = read_column(path);
  REQUIRE(entries.size() == column.size());
  for(size_t i = 0; i < column.size(); ++i)
    DIFF_PREC(column[i], El::BigFloat(entries[i], 10), file_precision);
}
}

TEST_CASE("solve")
{
  const auto &env = Test_Util::environment();
  const Temp_Directory temp;
  auto parameters = quiet_parameters();

  SECTION("result")
  {
    INFO("The Solution has the numbers of the output files.");
    parameters.out_directory = temp.path / "out";
    parameters.write_solution = Write_Solution("x,y,z,X,Y");
    const auto solution = solve(env, end_to_end_sdp("1d"), parameters);

    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
    CHECK(solution.num_iterations > 2);
    CHECK(solution.duality_gap < parameters.solver.duality_gap_threshold);
    CHECK(
      solution.primal_error
      == El::Max(solution.primal_error_matrix, solution.primal_error_vector));
    CHECK(solution.y.size() == 1);
    // This problem's constant is 0, b = -1
    DIFF(solution.dual_objective, -solution.y.at(0));

    // The only block, shared by all ranks
    REQUIRE(solution.block_indices() == std::vector<size_t>{0});
    const El::DistMatrix<El::BigFloat, El::STAR, El::STAR> x(solution.x(0));
    std::vector<El::BigFloat> x_vector;
    for(int64_t row = 0; row < x.Height(); ++row)
      x_vector.push_back(x.GetLocal(row, 0));
    CHECK(solution.X(0, 0).Height() == solution.Y(0, 0).Height());
    CHECK(solution.X(0, 0).Height() > 0);
    CHECK(solution.X(0, 1).Height() == solution.Y(0, 1).Height());

    CHECK(solution.z.has_value() == (El::mpi::Rank() == 0));
    El::mpi::Barrier();
    if(El::mpi::Rank() == 0)
      {
        const auto out = parameters.out_directory;
        check_column(solution.y, out / "y.txt");
        check_column(x_vector, out / "x_0.txt");
        const auto z = read_column(out / "z.txt");
        REQUIRE(solution.z->size() == z.size());
        for(size_t i = 0; i < z.size(); ++i)
          {
            // All digits of z.txt
            Scoped_Boost_Float_Precision precision(2000);
            CAPTURE(i, z[i]);
            const Boost_Float difference
              = abs(solution.z->at(i) - Boost_Float(z[i]));
            CHECK(difference <= ldexp(abs(Boost_Float(z[i])), -800));
          }
        CHECK(fs::exists(out / "X_matrix_1.txt"));
        CHECK(fs::exists(out / "out.json"));
        std::ifstream is(out / "iterations.json");
        const std::string iterations{std::istreambuf_iterator<char>(is), {}};
        int64_t count = 0;
        for(size_t pos = 0;
            (pos = iterations.find("\"iteration\"", pos)) != std::string::npos;
            ++pos)
          ++count;
        CHECK(count == solution.num_iterations);
      }
  }

  SECTION("no files")
  {
    INFO("The default parameters write no files, and an empty path is not "
         "the current directory.");
    parameters.verbosity = GENERATE(Verbosity::none, Verbosity::debug);
    CAPTURE(parameters.verbosity);
    parameters.solver.checkpoint_interval = 0;
    parameters.solver.max_iterations = 3;
    const auto sdp = end_to_end_sdp("1d-constraints");
    const auto sdpa_path = fs::absolute("test/data/SDPLIB/data/hinf1.dat-s");
    if(El::mpi::Rank() == 0)
      {
        // Not to be read as a checkpoint
        std::ofstream(temp.path / "x_0.txt") << "invalid";
        std::ofstream(temp.path / "checkpoint.0") << "invalid";
        std::ofstream(temp.path / "block_timings") << "invalid";
      }
    El::mpi::Barrier();
    {
      const Scoped_Directory_Without_Output directory(temp.path);
      const auto solution = solve(env, sdp, parameters);
      CHECK(solution.num_iterations == 3);
      CHECK(solution.terminate_reason
            == SDP_Solver_Terminate_Reason::MaxIterationsExceeded);
      CHECK(Sdpa::solve(env, sdpa_path, parameters).num_iterations == 3);
    }
    El::mpi::Barrier();
    if(El::mpi::Rank() == 0)
      {
        const auto num_files
          = std::distance(fs::recursive_directory_iterator(temp.path), {});
        CHECK(num_files == 3);
      }
  }

  SECTION("SIGTERM")
  {
    INFO("solve() returns, after it has written a checkpoint.");
    parameters.no_final_checkpoint = true;
    parameters.solver.checkpoint_out = temp.path / "ck";
    const Environment sigterm_env(0, nullptr, Sigterm_Handling::stop_solver);
    // One rank is enough
    if(El::mpi::Rank() == El::mpi::Size() - 1)
      std::raise(SIGTERM);
    const auto solution = solve(sigterm_env, end_to_end_sdp("1d"), parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::SIGTERM_Received);
    CHECK(solution.num_iterations == 0);
    CHECK(fs::exists(temp.path / "ck" / "checkpoint.json"));
  }

  SECTION("maximum runtime")
  {
    INFO("The ranks' clocks differ, but all ranks have the same reason.");
    // Different limits instead of different clocks: only rank 0 is out of time
    parameters.solver.max_runtime = El::mpi::Rank() == 0 ? 0 : 1000;
    const auto solution = solve(env, end_to_end_sdp("1d"), parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::MaxRuntimeExceeded);
  }

  SECTION("wrong precision")
  {
    parameters.solver.precision = 128;
    CHECK_THROWS_WITH(solve(env, end_to_end_sdp("1d"), parameters),
                      Catch::Matchers::ContainsSubstring(
                        "precision=128 is not the current precision"));
  }

  SECTION("SDP_Source")
  {
    INFO("An SDP in memory gives the same as the directory.");
    // The third one has 98 blocks of 1 to 10 sample points and N = 19
    const std::string name
      = GENERATE("1d", "1d-constraints", "dfibo-0-0-j=3-c=3.0000-d=3-s=6");
    CAPTURE(name);
    parameters.solver.max_iterations = 5;
    const auto sdp_path = end_to_end_sdp(name);
    const Memory_Source source(sdp_path);
    const auto expected = solve(env, sdp_path, parameters);
    const auto solution = solve(env, source, parameters);
    CHECK(solution.num_iterations == 5);
    CHECK(source.read_calls > 0);
    check_equal(solution, expected);
    REQUIRE(solution.z.has_value() == expected.z.has_value());
    if(solution.z.has_value())
      {
        REQUIRE(solution.z->size() == expected.z->size());
        for(size_t i = 0; i < solution.z->size(); ++i)
          DIFF_PREC(to_BigFloat(solution.z->at(i)),
                    to_BigFloat(expected.z->at(i)), 500);
      }
  }

  SECTION("invalid SDP_Source")
  {
    INFO("Every rank throws: the source has only one block, shared by all.");
    Memory_Source source(end_to_end_sdp("1d"));
    auto &block = source.blocks.at(0);
    std::string error;
    // Not `if(...) return` in the sections: Catch2 would skip those after them
    if(El::mpi::Size() > 1)
      {
        error = "differ between ranks";
        SECTION("sizes differ between ranks")
        {
          if(El::mpi::Rank() == 1)
            source.sizes.at(0).num_points += 1;
        }
        SECTION("number of blocks differs between ranks")
        {
          if(El::mpi::Rank() == 1)
            source.sizes.push_back({1, 1});
        }
        SECTION("N differs between ranks")
        {
          if(El::mpi::Rank() == 0)
            source.sdp_objective.b.emplace_back(1);
        }
      }
    SECTION("no blocks")
    {
      source.sizes.clear();
      error = "SDP_Source has no blocks";
    }
    SECTION("empty block")
    {
      source.sizes.at(0).num_points = 0;
      error = "block 0 has dim=1, num_points=0";
    }
    SECTION("b is empty")
    {
      source.sdp_objective.b.clear();
      error = "objective().b is empty";
    }
    SECTION("length of the normalization")
    {
      source.sdp_objective.normalization->pop_back();
      error = "normalization has length 1, expected N+1=2";
    }
    SECTION("normalization is zero")
    {
      source.sdp_objective.normalization
        = std::vector<El::BigFloat>(2, El::BigFloat(0));
      error = "normalization is zero";
    }
    SECTION("B")
    {
      block.B.Resize(block.B.Height(), 2);
      error = "read_block(0): B is 5 x 2, expected 5 x 1";
    }
    SECTION("c")
    {
      block.c.pop_back();
      error = "read_block(0): c is 4 x 1, expected 5 x 1";
    }
    SECTION("bilinear_bases")
    {
      block.bilinear_bases[1].Resize(3, 5);
      error = "read_block(0): bilinear_bases[1] is 3 x 5, expected 2 x 5";
    }
    CHECK_THROWS_WITH(solve(env, source, parameters),
                      Catch::Matchers::ContainsSubstring(error));
  }

  SECTION("SDPA")
  {
    parameters.out_directory = temp.path / "out";
    parameters.write_solution = Write_Solution("x,X,Y");
    parameters.solver.max_iterations = 5;
    const auto solution = Sdpa::solve(
      env, fs::absolute("test/data/SDPLIB/data/hinf1.dat-s"), parameters);
    CHECK(solution.num_iterations == 5);
    CHECK(solution.x.size() == 13);
    for(size_t b = 0; b < solution.block_indices().size(); ++b)
      {
        CHECK(solution.X(b).Height() > 0);
        CHECK(solution.X(b).Height() == solution.Y(b).Height());
      }
    El::mpi::Barrier();
    if(El::mpi::Rank() == 0)
      check_column(solution.x, parameters.out_directory / "x.txt");
  }
}
}

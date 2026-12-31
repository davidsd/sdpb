#include "sdpb/solve/solve.hxx"
#include "sdpb/solve/Solution_Data.hxx"
#include "sdpb/pmp2sdp/Block_File_Format.hxx"
#include "sdpb/sdp_solve/SDP/read_block_data/Block_Data_Parse_Result.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"
#include "test_util/diff.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <csignal>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

// solve(): the result in memory, which files it writes, and an SDP in memory.
// Works on any number of ranks (on one node) that have two processors each;
// CTest runs it on 2. Reads test/data from the current directory, SDPB's
// source directory. Checks on one rank before a collective are CHECKs, not
// REQUIREs: a REQUIRE that fails on some ranks only would leave the others
// waiting.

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
    mpi::Broadcast(pid, 0, mpi::COMM_WORLD);
    path = fs::temp_directory_path()
           / ("sdpb_unit_tests_solve_" + std::to_string(pid));
    if(mpi::Rank() == 0)
      {
        fs::remove_all(path);
        fs::create_directories(path);
      }
    mpi::Barrier(mpi::COMM_WORLD);
  }
  Temp_Directory(const Temp_Directory &) = delete;
  Temp_Directory &operator=(const Temp_Directory &) = delete;
  ~Temp_Directory()
  {
    std::error_code error;
    mpi::Barrier(mpi::COMM_WORLD);
    if(mpi::Rank() == 0)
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

std::vector<BigFloat> to_vector(const Matrix &matrix)
{
  std::vector<BigFloat> result;
  for(int64_t column = 0; column < matrix.Width(); ++column)
    for(int64_t row = 0; row < matrix.Height(); ++row)
      result.push_back(matrix.Get(row, column));
  return result;
}

std::vector<BigFloat> to_vector(const rapidjson::Value &array)
{
  std::vector<BigFloat> result;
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
    sdp_objective.constant = BigFloat(objectives["constant"].GetString(), 10);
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
  [[nodiscard]] SDP_Block read_block(const size_t i) const override
  {
    ++read_calls;
    SDPB_ASSERT(!throws, "no block ", i);
    return blocks.at(i);
  }

  std::vector<SDP_Block_Size> sizes;
  SDP_Objective sdp_objective;
  std::vector<SDP_Block> blocks;
  bool throws = false;
  mutable size_t read_calls = 0;
};

// All bits
void check_equal(const Solution &a, const Solution &b)
{
  CHECK(a.terminate_reason == b.terminate_reason);
  CHECK(a.num_iterations == b.num_iterations);
  DIFF_PREC(a.primal_objective, b.primal_objective, -1);
  DIFF_PREC(a.dual_objective, b.dual_objective, -1);
  DIFF_PREC(a.y, b.y, -1);
}

// All bits of x, X and Y
void check_equal_blocks(const Solution &a, const Solution &b)
{
  REQUIRE(a.block_indices() == b.block_indices());
  for(size_t i = 0; i < a.block_indices().size(); ++i)
    {
      CAPTURE(i);
      DIFF_PREC(to_vector(a.x(i)), to_vector(b.x(i)), -1);
      for(const size_t parity : {0, 1})
        {
          DIFF_PREC(to_vector(a.X(i, parity)), to_vector(b.X(i, parity)), -1);
          DIFF_PREC(to_vector(a.Y(i, parity)), to_vector(b.Y(i, parity)), -1);
        }
    }
}

void check_column(const std::vector<BigFloat> &column, const fs::path &path)
{
  CAPTURE(path);
  const auto entries = read_column(path);
  REQUIRE(entries.size() == column.size());
  for(size_t i = 0; i < column.size(); ++i)
    DIFF_PREC(column[i], BigFloat(entries[i], 10), file_precision);
}
}

TEST_CASE("solve")
{
  Test_Util::skip_without_two_processors_per_rank();
  const auto &env = Test_Util::environment();
  const Temp_Directory temp;
  auto parameters = quiet_parameters();

  SECTION("one process cannot resolve the memory limit")
  {
    const String_To_Memory_Limit_Translator memory(mpi::Rank() == 0 ? 0
                                                                    : 4096);
    parameters.solver.max_memory = Solver_Parameters(memory).max_memory;
    CHECK_THROWS_WITH(solve(env, end_to_end_sdp("1d"), parameters),
                      Catch::Matchers::ContainsSubstring(
                        "Resolving maxMemory failed on rank=0"));
  }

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
    CHECK(solution.primal_error
          == Max(solution.primal_error_matrix, solution.primal_error_vector));
    CHECK(solution.y.size() == 1);
    // This problem's constant is 0, b = -1
    DIFF(solution.dual_objective, -solution.y.at(0));

    // Rank 0 has the only block
    REQUIRE(solution.block_indices()
            == std::vector<size_t>(mpi::Rank() == 0 ? 1 : 0));
    if(mpi::Rank() == 0)
      {
        CHECK(solution.X(0, 0).Height() == solution.Y(0, 0).Height());
        CHECK(solution.X(0, 0).Height() > 0);
        CHECK(solution.X(0, 1).Height() == solution.Y(0, 1).Height());
      }

    CHECK(solution.z.has_value() == (mpi::Rank() == 0));
    mpi::Barrier(mpi::COMM_WORLD);
    if(mpi::Rank() == 0)
      {
        const auto out = parameters.out_directory;
        check_column(solution.y, out / "y.txt");
        check_column(to_vector(solution.x(0)), out / "x_0.txt");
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
    if(mpi::Rank() == 0)
      {
        // Not to be read as a checkpoint
        std::ofstream(temp.path / "x_0.txt") << "invalid";
        std::ofstream(temp.path / "checkpoint.0") << "invalid";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    {
      const Scoped_Directory_Without_Output directory(temp.path);
      const auto cout_precision = std::cout.precision();
      const auto cout_flags = std::cout.flags();
      const auto solution = solve(env, sdp, parameters);
      CHECK(solution.num_iterations == 3);
      CHECK(solution.terminate_reason
            == SDP_Solver_Terminate_Reason::MaxIterationsExceeded);
      CHECK(Sdpa::solve(env, sdpa_path, parameters).num_iterations == 3);
      CHECK(std::cout.precision() == cout_precision);
      CHECK(std::cout.flags() == cout_flags);
    }
    mpi::Barrier(mpi::COMM_WORLD);
    if(mpi::Rank() == 0)
      {
        const auto num_files
          = std::distance(fs::recursive_directory_iterator(temp.path), {});
        CHECK(num_files == 2);
      }
  }

  SECTION("two paths of one checkpoint directory")
  {
    INFO("A solve can continue from the directory that it writes to.");
    const auto sdp_path = end_to_end_sdp("1d");
    parameters.solver.checkpoint_out = temp.path / "ck";
    parameters.solver.max_iterations = 1;
    auto expected = solve(env, sdp_path, parameters);
    if(mpi::Rank() == 0)
      fs::create_directory_symlink("ck", temp.path / "link");
    mpi::Barrier(mpi::COMM_WORLD);
    parameters.require_initial_checkpoint = true;
    auto without_files = parameters;
    without_files.solver.checkpoint_out.clear();
    without_files.require_initial_checkpoint = false;
    for(const std::string checkpoint_in : {"ck", "./ck", "link"})
      {
        CAPTURE(checkpoint_in);
        parameters.solver.checkpoint_in = temp.path / checkpoint_in;
        const auto solution = solve(env, sdp_path, parameters);
        expected = solve(env, sdp_path, without_files, std::move(expected));
        check_equal(solution, expected);
        check_equal_blocks(solution, expected);
      }
  }

  SECTION("SIGTERM")
  {
    INFO("solve() returns, after it has written the result and a checkpoint.");
    parameters.no_final_checkpoint = true;
    parameters.solver.checkpoint_out = temp.path / "ck";
    const Environment sigterm_env(0, nullptr, Sigterm_Handling::stop_solver);
    // One rank is enough
    if(mpi::Rank() == mpi::Size() - 1)
      std::raise(SIGTERM);
    parameters.out_directory = temp.path / "out";
    const auto solution = solve(sigterm_env, end_to_end_sdp("1d"), parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::SIGTERM_Received);
    CHECK(solution.num_iterations == 0);
    mpi::Barrier(mpi::COMM_WORLD);
    CHECK(fs::exists(temp.path / "ck" / "checkpoint.json"));
    if(mpi::Rank() == 0)
      for(const std::string file : {"out.txt", "x_0.txt", "y.txt",
                                    "c_minus_By/c_minus_By.json", "out.json"})
        {
          CAPTURE(file);
          const auto file_path = parameters.out_directory / file;
          // is_empty() throws if there is no file
          CHECK((fs::exists(file_path) && !fs::is_empty(file_path)));
        }
    mpi::Barrier(mpi::COMM_WORLD);
  }

  SECTION("maximum runtime")
  {
    INFO("The ranks' clocks differ, but all ranks have the same reason.");
    // Different limits instead of different clocks: only rank 0 is out of time
    parameters.solver.max_runtime = mpi::Rank() == 0 ? 0 : 1000;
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

  SECTION("an ending without an answer")
  {
    INFO("solve() returns what it reached, and the reason.");
    // The first step of X reaches the largest number that is allowed
    parameters.solver.max_complementarity = BigFloat(1);
    const auto solution = solve(env, end_to_end_sdp("1d"), parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::MaxComplementarityExceeded);
    CHECK(solution.num_iterations == 0);
  }

  SECTION("first checkpoint leaves unrelated files alone")
  {
    const auto ck = parameters.solver.checkpoint_out = temp.path / "ck";
    parameters.solver.max_iterations = 1;
    if(mpi::Rank() == 0)
      {
        fs::create_directories(ck / "home");
        std::ofstream(ck / "home/checkpoint.json") << "{}";
        std::ofstream(ck / "home/keep") << "independent";
        fs::create_directories(ck / "higher_precision");
        std::ofstream(ck / "higher_precision/keep") << "independent";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    solve(env, end_to_end_sdp("1d"), parameters);
    CHECK(fs::exists(ck / "checkpoint.json"));
    CHECK(fs::exists(ck / "home/keep"));
    CHECK(fs::exists(ck / "higher_precision/keep"));
  }

  SECTION("retire only a consumed retry after a successful solve")
  {
    const auto ck = temp.path / "ck";
    const auto retry = ck / "higher_precision/iterate";
    const auto path = end_to_end_sdp("1d");
    parameters.out_directory = retry;
    parameters.write_solution = Write_Solution("x,y,X,Y");
    solve(env, path, parameters);
    if(mpi::Rank() == 0)
      std::ofstream(retry / "keep") << "independent";
    mpi::Barrier();
    parameters.solver.checkpoint_out = ck;
    parameters.out_directory = temp.path / "out";
    solve(env, path, parameters);
    mpi::Barrier();
    CHECK(is_regular_file(retry / "y.txt"));
    parameters.solver.checkpoint_in = retry;
    parameters.require_initial_checkpoint = true;
    parameters.no_final_checkpoint = GENERATE(false, true);
    const auto result = solve(env, path, parameters);
    mpi::Barrier();
    CHECK(result.terminate_reason
          == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
    CHECK(is_regular_file(retry / "keep"));
    CHECK(!exists(retry / "y.txt"));
    CHECK(!exists(retry / "X_matrix_0.txt"));
  }

  SECTION("a periodic checkpoint supersedes the consumed retry")
  {
    const auto ck = temp.path / "ck";
    const auto retry = ck / "higher_precision/iterate";
    const auto path = end_to_end_sdp("1d");
    parameters.out_directory = retry;
    parameters.write_solution = Write_Solution("x,y,X,Y");
    parameters.solver.max_iterations = 1;
    solve(env, path, parameters);
    parameters.out_directory.clear();
    parameters.no_final_checkpoint = true;
    parameters.solver.checkpoint_interval = 0;
    parameters.solver.checkpoint_in = retry;
    parameters.solver.checkpoint_out = ck;
    parameters.require_initial_checkpoint = true;
    solve(env, path, parameters);
    mpi::Barrier();
    CHECK(is_regular_file(ck / "checkpoint.json"));
    CHECK(!exists(retry / "y.txt"));
    CHECK(!exists(retry / "X_matrix_0.txt"));
    CHECK(is_regular_file(retry / "out.txt"));
  }

  SECTION("retry destinations cannot also receive a partial solution")
  {
    const auto ck = parameters.solver.checkpoint_out = temp.path / "ck";
    const auto name
      = GENERATE("higher_precision/iterate", "higher_precision/iterate.new",
                 "home", "home.new");
    parameters.out_directory = ck / name;
    parameters.no_final_checkpoint = true;
    parameters.solver.max_iterations = 0;
    parameters.solver.initial_matrix_scale_primal = BigFloat(0);
    CHECK_THROWS_WITH(
      solve(env, end_to_end_sdp("1d"), parameters),
      Catch::Matchers::ContainsSubstring("outside the checkpoint"));
    CHECK_FALSE(exists(ck / "higher_precision/request.json"));
  }

  SECTION("checkpoint under output must be separate from iteration data")
  {
    const auto out = parameters.out_directory = temp.path / "out";
    const auto ck = parameters.solver.checkpoint_out
      = out / GENERATE("ck", "c_minus_By/ck", "iterations.json/ck");
    parameters.solver.checkpoint_in = ck;
    parameters.solver.max_iterations = 0;
    if(mpi::Rank() == 0)
      {
        fs::create_directories(ck);
        std::ofstream(ck / "keep") << "independent";
        fs::create_directories(out / "c_minus_By.0");
        std::ofstream(out / "c_minus_By.0/keep") << "independent";
        if(!exists(out / "iterations.json"))
          std::ofstream(out / "iterations.json") << "[]";
        fs::create_directories(out / "c_minus_By");
      }
    mpi::Barrier();
    if(ck == out / "ck")
      {
        solve(env, end_to_end_sdp("1d"), parameters);
        CHECK(is_regular_file(ck / "checkpoint.json"));
        CHECK(is_regular_file(out / "iterations.1.json"));
      }
    else
      CHECK_THROWS_WITH(solve(env, end_to_end_sdp("1d"), parameters),
                        Catch::Matchers::ContainsSubstring("separate from"));
    CHECK(is_regular_file(ck / "keep"));
    CHECK(is_regular_file(out / "c_minus_By.0/keep"));
  }

  SECTION("a start in a separate subtree of the checkpoint directory")
  {
    const auto ck = temp.path / "ck";
    const auto start = ck / "working_basis/ck/home";
    const auto path = end_to_end_sdp("1d");
    parameters.solver.checkpoint_out = start;
    const auto first = solve(env, path, parameters);
    parameters.solver.checkpoint_in = start;
    parameters.require_initial_checkpoint = true;
    parameters.solver.checkpoint_out = ck;
    const auto second = solve(env, path, parameters);
    mpi::Barrier();
    CHECK(is_regular_file(start / "checkpoint.json"));
    CHECK(is_regular_file(ck / "checkpoint.json"));
    CHECK(second.terminate_reason
          == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
    DIFF_PREC(second.primal_objective, first.primal_objective, 80);
  }

  SECTION("a request follows its checkpoint in the same directory")
  {
    const auto ck = parameters.solver.checkpoint_out
      = fs::relative(temp.path / "ck");
    const auto retry = ck / "higher_precision";
    const auto path = end_to_end_sdp("1d");
    parameters.solver.max_iterations = 0;
    parameters.solver.initial_matrix_scale_primal = BigFloat(0);
    solve(env, path, parameters);
    mpi::Barrier();
    CHECK(is_regular_file(retry / "request.json"));

    CHECK(fs::path(read_json(retry / "request.json")["iterate"].GetString())
            .is_absolute());

    SECTION("binary restart at higher precision")
    {
      parameters.solver.checkpoint_in = ck;
      const auto bits = parameters.solver.precision;
      parameters.solver.precision += 128;
      Environment::set_precision(parameters.solver.precision);
      const auto second = solve(env, path, parameters);
      Environment::set_precision(bits);
      mpi::Barrier();
      CHECK(second.terminate_reason
            == SDP_Solver_Terminate_Reason::HigherPrecisionNeeded);
      CHECK(is_regular_file(retry / "iterate/y.txt"));
      CHECK(read_json(ck / "checkpoint.json")["current"].GetInt64() == 2);
    }

    SECTION("killed after removing the request and before retiring its text")
    {
      if(mpi::Rank() == 0)
        {
          fs::remove(retry / "request.json");
          std::ofstream(retry / "iterate/keep") << "unrelated";
        }
      mpi::Barrier();
      parameters.solver.checkpoint_in = ck;
      solve(env, path, parameters);
      mpi::Barrier();
      CHECK(is_regular_file(retry / "iterate.0/keep"));
      CHECK(is_regular_file(retry / "iterate.0/y.txt"));
      CHECK(is_regular_file(retry / "request.json"));
    }

    SECTION("the same generation number in another directory")
    {
      parameters.solver.checkpoint_out = temp.path / "other";
      solve(env, path, parameters);
      parameters.solver.checkpoint_in = parameters.solver.checkpoint_out;
      parameters.solver.checkpoint_out = ck;
      CHECK_THROWS_WITH(
        solve(env, path, parameters),
        Catch::Matchers::ContainsSubstring("unused precision"));
      CHECK(is_regular_file(retry / "request.json"));
      CHECK(is_regular_file(retry / "iterate/y.txt"));
    }

    SECTION("an older checkpoint cannot answer a later request")
    {
      if(mpi::Rank() == 0)
        {
          fs::rename(retry, temp.path / "saved");
          fs::copy_file(ck / "checkpoint.json", temp.path / "old.json");
        }
      mpi::Barrier();
      solve(env, path, parameters);
      mpi::Barrier();
      if(mpi::Rank() == 0)
        fs::rename(temp.path / "old.json", ck / "checkpoint.json");
      mpi::Barrier();
      parameters.solver.checkpoint_in = ck;
      CHECK_THROWS_WITH(
        solve(env, path, parameters),
        Catch::Matchers::ContainsSubstring("unused precision"));
      CHECK(is_regular_file(retry / "request.json"));
      CHECK(is_regular_file(retry / "iterate/y.txt"));
    }
  }

  SECTION("a retry cannot remove an unrelated file")
  {
    const auto ck = parameters.solver.checkpoint_out = temp.path / "ck";
    const auto dir = ck / "higher_precision";
    const bool link = GENERATE(false, true);
    if(mpi::Rank() == 0)
      {
        fs::create_directories(ck);
        if(link)
          fs::create_directory_symlink(temp.path, dir);
        fs::create_directories(dir / "iterate");
        std::ofstream(dir / "iterate/y.txt") << "unrelated";
        if(link)
          std::ofstream(dir / "request.json") << "unrelated";
      }
    mpi::Barrier();
    parameters.no_final_checkpoint = true;
    parameters.solver.max_iterations = 0;
    parameters.solver.initial_matrix_scale_primal = BigFloat(0);
    CHECK_THROWS(solve(env, end_to_end_sdp("1d"), parameters));
    CHECK(is_regular_file(dir / "iterate/y.txt"));
    if(link)
      CHECK(is_regular_file(dir / "request.json"));
  }

  SECTION("a binary start leaves the unused text files alone")
  {
    const auto ck = temp.path / "ck";
    const auto retry = ck / "higher_precision/iterate";
    const auto path = end_to_end_sdp("1d");
    parameters.out_directory = retry;
    parameters.write_solution = Write_Solution("x,y,X,Y");
    solve(env, path, parameters);
    parameters.out_directory.clear();
    parameters.solver.checkpoint_out = retry;
    solve(env, path, parameters);
    parameters.solver.checkpoint_in = retry;
    parameters.solver.checkpoint_out = ck;
    solve(env, path, parameters);
    mpi::Barrier();
    CHECK(is_regular_file(retry / "y.txt"));
    CHECK(is_regular_file(retry / "X_matrix_0.txt"));
  }

  SECTION("failed precision retry preserves its previous iterate")
  {
    const auto ck = parameters.solver.checkpoint_out = temp.path / "ck";
    parameters.no_final_checkpoint = true;
    parameters.solver.max_iterations = 0;
    parameters.solver.initial_matrix_scale_primal = BigFloat(0);
    const auto path = end_to_end_sdp("1d");
    solve(env, path, parameters);
    const auto retry = ck / "higher_precision";
    CHECK(fs::is_regular_file(retry / "iterate/y.txt"));
    if(mpi::Rank() == 0)
      {
        std::ofstream(retry / "iterate/keep") << "complete";
        fs::create_directory(retry / "request.json.tmp");
      }
    mpi::Barrier(mpi::COMM_WORLD);
    parameters.solver.checkpoint_in = retry / "iterate";
    CHECK_THROWS_WITH(solve(env, path, parameters),
                      Catch::Matchers::ContainsSubstring("request.json.tmp"));
    CHECK(fs::is_regular_file(retry / "iterate/keep"));
    CHECK(fs::is_regular_file(retry / "iterate/y.txt"));
  }

  SECTION("replacing a retry and restarting between its renames")
  {
    const auto ck = parameters.solver.checkpoint_out = temp.path / "ck";
    const auto retry = ck / "higher_precision";
    const auto path = end_to_end_sdp("1d");
    parameters.no_final_checkpoint = true;
    parameters.solver.max_iterations = 0;
    parameters.solver.initial_matrix_scale_primal = BigFloat(0);
    solve(env, path, parameters);
    CHECK_THROWS(solve(env, path, parameters));
    parameters.solver.checkpoint_in = retry / "iterate";
    solve(env, path, parameters);
    CHECK(!exists(retry / "iterate.old"));
    if(mpi::Rank() == 0)
      {
        fs::rename(retry / "request.json", retry / "request.json.tmp");
        fs::rename(retry / "iterate", retry / "iterate.old");
        fs::copy(retry / "iterate.old", retry / "iterate.new",
                 fs::copy_options::recursive);
        std::ofstream(retry / "iterate.old/keep") << "unrelated";
        std::ofstream(retry / "iterate.new/y.txt") << "1 1\n-7\n";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    parameters.require_initial_checkpoint = true;
    parameters.solver.checkpoint_in = retry / "iterate";
    parameters.solver.initial_matrix_scale_primal = BigFloat(1);
    const auto solution = solve(env, path, parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::HigherPrecisionNeeded);
    CHECK(solution.dual_objective == BigFloat(0)); // staged point gives 7
    mpi::Barrier();
    CHECK(is_regular_file(retry / "iterate/y.txt"));
    CHECK(is_regular_file(retry / "iterate.old/keep"));
    CHECK(is_regular_file(retry / "iterate.new.0/y.txt"));
  }

  SECTION("X has no Cholesky decomposition")
  {
    INFO("The errors belong to the point that is returned.");
    // The primal residues P = -X and p = b of a point with x = 0, and the dual
    // residue, which does not depend on X
    parameters.solver.max_iterations = 0;
    parameters.solver.initial_matrix_scale_primal = BigFloat(1);
    const auto expected = solve(env, end_to_end_sdp("1d"), parameters);
    CHECK(expected.primal_error_matrix == BigFloat(1));
    CHECK(expected.primal_error_vector > BigFloat(0));
    CHECK(expected.dual_error > BigFloat(0));

    parameters.solver.initial_matrix_scale_primal = BigFloat(0);
    const auto solution = solve(env, end_to_end_sdp("1d"), parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::HigherPrecisionNeeded);
    CHECK(solution.num_iterations == 0);
    CHECK(solution.primal_error_matrix == BigFloat(0));
    CHECK(solution.primal_error_vector == expected.primal_error_vector);
    diff(solution.dual_error, expected.dual_error);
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
    // Each block once, by the process that has it
    CHECK(source.read_calls == solution.block_indices().size());
    check_equal(solution, expected);
    REQUIRE(solution.z.has_value() == expected.z.has_value());
    if(solution.z.has_value())
      {
        REQUIRE(solution.z->size() == expected.z->size());
        for(size_t i = 0; i < solution.z->size(); ++i)
          {
            // The directory has more digits of the normalization
            const auto &z = expected.z->at(i);
            CHECK(abs(solution.z->at(i) - z) <= ldexp(abs(z), -500));
          }
      }
  }

  SECTION("invalid SDP_Source")
  {
    INFO("Every rank throws. Rank 0 has the only block.");
    Memory_Source source(end_to_end_sdp("1d"));
    auto &block = source.blocks.at(0);
    std::string error;
    // Not `if(...) return` in the sections: Catch2 would skip those after them
    if(mpi::Size() > 1)
      {
        error = "differ between processes";
        SECTION("sizes differ between ranks")
        {
          if(mpi::Rank() == 1)
            source.sizes.at(0).num_points += 1;
        }
        SECTION("number of blocks differs between ranks")
        {
          if(mpi::Rank() == 1)
            source.sizes.push_back({1, 1});
        }
        SECTION("N differs between ranks")
        {
          if(mpi::Rank() == 0)
            source.sdp_objective.b.emplace_back(1);
        }
        SECTION("one rank has an empty normalization, another has none")
        {
          source.sdp_objective.normalization.reset();
          if(mpi::Rank() == 0)
            source.sdp_objective.normalization.emplace();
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
    SECTION("an exception on one rank")
    {
      source.throws = mpi::Rank() == 0;
      error = "no block 0";
    }
    SECTION("normalization is zero")
    {
      source.sdp_objective.normalization
        = std::vector<BigFloat>(2, BigFloat(0));
      error = "normalization is zero";
    }
    SECTION("B")
    {
      block.B = Matrix(block.B.Height(), 2);
      error = "read_block(0): B is 5 x 2, expected 5 x 1";
    }
    SECTION("c")
    {
      block.c.pop_back();
      error = "read_block(0): c is 4 x 1, expected 5 x 1";
    }
    SECTION("bilinear_bases")
    {
      block.bilinear_bases[1] = Matrix(3, 5);
      error = "read_block(0): bilinear_bases[1] is 3 x 5, expected 2 x 5";
    }
    CHECK_THROWS_WITH(solve(env, source, parameters),
                      Catch::Matchers::ContainsSubstring(error));
  }

  SECTION("checkpoint of another run")
  {
    INFO("One of another precision is converted. For others, the message says "
         "how they differ, also if the number of files does.");
    const auto sdp_path = end_to_end_sdp("1d");
    const auto ck = temp.path / "ck";
    parameters.solver.max_iterations = 1;
    parameters.solver.checkpoint_out = ck;
    auto first = solve(env, sdp_path, parameters);
    parameters.solver.checkpoint_out.clear();
    const auto check_error = [&](const std::string &error) {
      mpi::Barrier(mpi::COMM_WORLD);
      CHECK_THROWS_WITH(solve(env, sdp_path, parameters),
                        Catch::Matchers::ContainsSubstring(error));
      mpi::Barrier(mpi::COMM_WORLD);
    };
    SECTION("precision")
    {
      const auto expected = solve(env, sdp_path, parameters, std::move(first));
      parameters.solver.checkpoint_in = ck;
      const auto old_precision = parameters.solver.precision;
      parameters.solver.precision += 128;
      Environment::set_precision(parameters.solver.precision);
      const auto second = solve(env, sdp_path, parameters);
      CHECK(second.num_iterations == 1);
      DIFF_PREC(second.primal_objective, expected.primal_objective, 300);
      DIFF_PREC(second.dual_objective, expected.dual_objective, 300);
      Environment::set_precision(old_precision);
    }
    parameters.solver.checkpoint_in = ck;
    SECTION("inconsistent process counts")
    {
      if(mpi::Rank() == 0)
        {
          const auto name = [&](const int rank) {
            return ck / ("checkpoint_1_" + std::to_string(rank));
          };
          std::ifstream is(name(mpi::Size() - 1), std::ios::binary);
          std::string bytes{std::istreambuf_iterator<char>(is), {}};
          is.close();
          const auto size = " of " + std::to_string(mpi::Size());
          const auto position = bytes.find(size + ", blocks");
          CHECK(position != std::string::npos);
          if(position != std::string::npos)
            bytes.replace(position, size.size(),
                          " of " + std::to_string(mpi::Size() + 1));
          std::ofstream(name(mpi::Size() - 1), std::ios::binary) << bytes;
          if(mpi::Size() == 1)
            fs::copy_file(name(0), name(1));
        }
      check_error("checkpoint_1_"
                  + std::to_string(mpi::Size() == 1 ? 1 : mpi::Size() - 1));
    }
    SECTION("earlier version")
    {
      if(mpi::Rank() == 0)
        {
          fs::remove_all(ck);
          fs::create_directories(ck);
          for(int rank = 0; rank <= mpi::Size(); ++rank)
            std::ofstream(ck / ("checkpoint." + std::to_string(rank)))
              << std::string(1000, 'x');
        }
      check_error("written by an earlier version of SDPB");
    }
  }

  SECTION("warm start")
  {
    INFO("A Solution starts a solve as a binary checkpoint does.");
    const std::string name
      = GENERATE("1d", "1d-constraints", "dfibo-0-0-j=3-c=3.0000-d=3-s=6");
    CAPTURE(name);
    const auto sdp_path = end_to_end_sdp(name);
    parameters.solver.max_iterations = 4;
    parameters.solver.checkpoint_out = temp.path / "ck";
    auto first = solve(env, sdp_path, parameters);
    const auto first_objective = first.primal_objective;

    auto from_checkpoint = parameters;
    from_checkpoint.solver.checkpoint_out.clear();
    from_checkpoint.solver.checkpoint_in = temp.path / "ck";
    from_checkpoint.require_initial_checkpoint = true;
    const auto expected = solve(env, sdp_path, from_checkpoint);
    CHECK(expected.primal_objective != first_objective);

    // Its own checkpoint can be read again
    parameters.solver.checkpoint_out = temp.path / "ck2";
    const auto second
      = solve(env, Memory_Source(sdp_path), parameters, std::move(first));
    check_equal(second, expected);
    check_equal_blocks(second, expected);
    from_checkpoint.solver.checkpoint_in = temp.path / "ck2";
    const auto restarted = solve(env, sdp_path, from_checkpoint);

    parameters.solver.checkpoint_out.clear();
    auto third = solve(env, sdp_path, parameters);
    CHECK(third.primal_objective == first_objective);

    // One solution starts several solves. They don't change it.
    const auto original = third.copy();
    check_equal(original, third);
    CHECK(original.z == third.z);
    CHECK(original.primal_error == third.primal_error);
    CHECK(original.primal_error_matrix == third.primal_error_matrix);
    CHECK(original.primal_error_vector == third.primal_error_vector);
    CHECK(original.dual_error == third.dual_error);
    CHECK(original.duality_gap == third.duality_gap);
    check_equal_blocks(original, third);
    for(int i = 0; i < 2; ++i)
      {
        const auto repeated
          = solve(env, sdp_path, parameters, original.copy());
        check_equal(repeated, expected);
        check_equal_blocks(repeated, expected);
      }
    check_equal(original, third);
    check_equal_blocks(original, third);

    third = solve(env, sdp_path, parameters, std::move(third));
    check_equal(third, expected);
    check_equal_blocks(third, expected);
    third = solve(env, sdp_path, parameters, std::move(third));
    check_equal(third, restarted);
    check_equal_blocks(third, restarted);
  }

  SECTION("warm start for another SDP")
  {
    INFO("From a solution with a large duality gap, fewer iterations than "
         "anew. An optimal solution can be a worse start than none.");
    Memory_Source source(end_to_end_sdp("1d"));
    auto first_parameters = parameters;
    first_parameters.solver.duality_gap_threshold = BigFloat("1e-2", 10);
    auto first = solve(env, source, first_parameters);
    for(auto &block : source.blocks)
      for(size_t p = 0; p < block.c.size(); ++p)
        block.c[p] *= BigFloat(1) + BigFloat("1e-4", 10) * BigFloat(p % 3);
    const auto expected = solve(env, source, parameters);
    const auto second = solve(env, source, parameters, std::move(first));
    for(const auto *solution : {&expected, &second})
      CHECK(solution->terminate_reason
            == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
    CHECK(second.num_iterations < expected.num_iterations / 2);
    DIFF_PREC(second.dual_objective, expected.dual_objective, 60);
  }

  SECTION("warm start with another y")
  {
    const auto sdp_path = end_to_end_sdp("1d");
    parameters.solver.max_iterations = 3;
    auto start = solve(env, sdp_path, parameters);
    parameters.solver.max_iterations = 0;
    const auto unchanged = solve(env, sdp_path, parameters, start.copy());
    CHECK(unchanged.y == start.y);
    CHECK(unchanged.dual_objective == start.dual_objective);

    start.y.at(0) += BigFloat("0.1", 10);
    const auto from_copy = solve(env, sdp_path, parameters, start.copy());
    DIFF(from_copy.y, start.y);
    CHECK(from_copy.dual_objective != unchanged.dual_objective);
    check_equal_blocks(from_copy, unchanged);
    const auto expected_y = start.y;
    const auto moved = solve(env, sdp_path, parameters, std::move(start));
    DIFF(moved.y, expected_y);
    CHECK(moved.dual_objective == from_copy.dual_objective);
  }

  SECTION("invalid warm start")
  {
    parameters.solver.max_iterations = 1;
    Memory_Source source(end_to_end_sdp("1d"));
    auto start = solve(env, source, parameters);
    SECTION("precision of the saved matrices")
    {
      auto data = std::move(start).take_data();
      data->precision = 64;
      CHECK_THROWS_WITH(
        solve(env, source, parameters, Solution(std::move(data))),
        Catch::Matchers::ContainsSubstring(
          "warm_start is from a solve with precision"));
    }
    SECTION("different block ownership")
    {
      auto data = std::move(start).take_data();
      if(mpi::Rank() == 0)
        data->block_info.block_indices.push_back(0);
      Solution other(std::move(data));
      other.y = start.y;
      CHECK_THROWS_WITH(
        solve(env, source, parameters, std::move(other)),
        Catch::Matchers::ContainsSubstring("different block ownership"));
    }
    SECTION("length of y")
    {
      for(const size_t size : {0, 2})
        {
          CAPTURE(size);
          auto wrong = start.copy();
          wrong.y.resize(size);
          CHECK_THROWS_WITH(
            solve(env, source, parameters, std::move(wrong)),
            Catch::Matchers::ContainsSubstring(
              "warm_start.y has length " + std::to_string(size) + ", not 1"));
        }
    }
    SECTION("y differs between processes")
    {
      if(mpi::Size() == 1)
        return;
      if(mpi::Rank() == 1)
        start.y.at(0) += BigFloat(1);
      CHECK_THROWS_WITH(solve(env, source, parameters, std::move(start)),
                        Catch::Matchers::ContainsSubstring(
                          "warm_start.y must be the same on all processes"));
    }
    SECTION("block sizes")
    {
      CHECK_THROWS_WITH(solve(env, end_to_end_sdp("1d-constraints"),
                              parameters, std::move(start)),
                        Catch::Matchers::ContainsSubstring(
                          "solution of an SDP with other block sizes"));
    }
    SECTION("N")
    {
      source.sdp_objective.b.emplace_back(1);
      source.sdp_objective.normalization.reset();
      auto &B = source.blocks.at(0).B;
      B = Matrix(B.Height(), 2);
      for(int64_t row = 0; row < B.Height(); ++row)
        for(const int64_t column : {0, 1})
          B.Set(row, column, BigFloat(1));
      CHECK_THROWS_WITH(solve(env, source, parameters, std::move(start)),
                        Catch::Matchers::ContainsSubstring(
                          "warm_start has N=1, the SDP has N=2"));
    }
    SECTION("moved from")
    {
      const auto moved = std::move(start);
      CHECK(moved.block_indices().size() == (mpi::Rank() == 0 ? 1 : 0));
      // NOLINTNEXTLINE(bugprone-use-after-move)
      CHECK_THROWS_WITH(start.block_indices(),
                        Catch::Matchers::ContainsSubstring("moved from"));
      // NOLINTNEXTLINE(bugprone-use-after-move)
      CHECK_THROWS_WITH(solve(env, source, parameters, std::move(start)),
                        Catch::Matchers::ContainsSubstring("moved from"));
    }
    SECTION("precision")
    {
      Environment::set_precision(parameters.solver.precision + 64);
      auto more_precise = parameters;
      more_precise.solver.precision += 64;
      CHECK_THROWS_WITH(
        solve(env, end_to_end_sdp("1d"), more_precise, std::move(start)),
        Catch::Matchers::ContainsSubstring(
          "warm_start is from a solve with precision"));
      Environment::set_precision(parameters.solver.precision);
    }
    SECTION("checkpoint")
    {
      parameters.solver.checkpoint_in = temp.path;
      CHECK_THROWS_WITH(solve(env, source, parameters, std::move(start)),
                        Catch::Matchers::ContainsSubstring(
                          "Both warm_start and solver.checkpoint_in="));
    }
    SECTION("another problem")
    {
      // Independently vary the sampling points and the eliminated component.
      const bool different_points = GENERATE(true, false);
      CAPTURE(different_points);
      Problem_Record record;
      record.blocks.resize(1);
      record.blocks[0].dim = source.sizes.at(0).dim;
      record.blocks[0].num_points = source.sizes.at(0).num_points;
      for(const std::string name : {"a", "b"})
        {
          record.eliminated = 0;
          if(different_points)
            record.points = "points " + name;
          else if(name == "b")
            record.eliminated = 1;
          if(mpi::Rank() != 0)
            continue;
          fs::copy(end_to_end_sdp("1d"), temp.path / name);
          std::ofstream(temp.path / name / "control.json")
            << R"({"num_blocks": 1, "problem": )" << to_json(record) << "}";
        }
      mpi::Barrier(mpi::COMM_WORLD);
      auto a = solve(env, temp.path / "a", parameters);
      a = solve(env, temp.path / "a", parameters, std::move(a));
      if(!different_points)
        {
          CHECK_THROWS_WITH(solve(env, temp.path / "b", parameters),
                            Catch::Matchers::ContainsSubstring(
                              "eliminated component disagrees"));
          mpi::Barrier(mpi::COMM_WORLD);
          if(mpi::Rank() == 0)
            std::ofstream(temp.path / "b" / "normalization.json")
              << R"({"normalization":["2","1"],"eliminated":1})";
          mpi::Barrier(mpi::COMM_WORLD);
        }
      CHECK_THROWS_WITH(
        solve(env, temp.path / "b", parameters, std::move(a)),
        Catch::Matchers::ContainsSubstring(
          "The state in warm_start belongs to another problem"));
    }
  }

  SECTION("invalid normalization")
  {
    INFO("solve() fails on all ranks, before the solve. Only rank 0 reads "
         "the normalization.");
    const auto sdp_path = temp.path / "sdp";
    if(mpi::Rank() == 0)
      {
        fs::copy(end_to_end_sdp("1d"), sdp_path);
        std::ofstream(sdp_path / "normalization.json")
          << R"({"normalization": ["0", "0"]})";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    CHECK_THROWS_WITH(solve(env, sdp_path, parameters),
                      Catch::Matchers::ContainsSubstring(
                        "Missing or zero eliminated component"));
    mpi::Barrier(mpi::COMM_WORLD);
    if(mpi::Rank() == 0)
      fs::remove(sdp_path / "normalization.json");
    mpi::Barrier(mpi::COMM_WORLD);
    parameters.solver.max_iterations = 1;
    // write_solution has no effect without out_directory
    parameters.write_solution = Write_Solution("z");
    CHECK(!solve(env, sdp_path, parameters).z.has_value());
    parameters.out_directory = temp.path / "out";
    CHECK_THROWS_WITH(solve(env, sdp_path, parameters),
                      Catch::Matchers::ContainsSubstring(
                        "Please provide SDP with valid normalization.json"));
  }

  SECTION("missing objectives")
  {
    INFO("Only rank 0 reads them, but solve() fails on all ranks.");
    const auto sdp_path = temp.path / "sdp";
    if(mpi::Rank() == 0)
      {
        fs::copy(end_to_end_sdp("1d"), sdp_path);
        fs::remove(sdp_path / "objectives.json");
      }
    mpi::Barrier(mpi::COMM_WORLD);
    CHECK_THROWS_WITH(solve(env, sdp_path, parameters),
                      Catch::Matchers::ContainsSubstring(
                        "Reading the objectives failed on rank=0"));
    mpi::Barrier(mpi::COMM_WORLD);
  }

  SECTION("the folder of a loaded SDP changes")
  {
    INFO("The checkpoint in the original basis uses the factors that were "
         "there when the SDP was read. It is not written for an SDP that "
         "doesn't say which weights were changed.");
    // The problem of test/working_basis.sh. In the original basis x = 4 x'.
    const auto sdp_path = temp.path / "sdp", start = temp.path / "start";
    const bool has_factors = GENERATE(true, false);
    CAPTURE(has_factors);
    const auto write_factor = [&](const std::string &factor) {
      if(mpi::Rank() == 0)
        std::ofstream(sdp_path / "pmp_info.json")
          << R"([{"index": 0, "startMeasureFactors": [")" << factor
          << R"("]}])";
      mpi::Barrier(mpi::COMM_WORLD);
    };
    if(mpi::Rank() == 0)
      {
        fs::create_directories(sdp_path / "frame");
        fs::create_directories(start);
        const auto write = [](const fs::path &path, const std::string &text) {
          std::ofstream(path) << text;
        };
        const std::string normalization
          = R"({"normalization": ["1", "0"], "eliminated": 0})";
        write(sdp_path / "control.json",
              has_factors ? R"({"num_blocks": 1, "start_measure_blocks": [0]})"
                          : R"({"num_blocks": 1})");
        write(sdp_path / "block_info_0.json",
              R"({"dim": 1, "num_points": 1})");
        write(sdp_path / "normalization.json", normalization);
        write(sdp_path / "objectives.json",
              R"({"b": ["1"], "constant": "0"})");
        write(sdp_path / "block_data_0.json",
              R"({"B": [["1"]], "c": ["4"], "bilinear_bases_even": [["1"]],
                  "bilinear_bases_odd": []})");
        write(sdp_path / "frame/normalization.json", normalization);
        write(sdp_path / "frame/frame.json", R"({"Q_precision": 512})");
        write(sdp_path / "frame/basis.txt",
              "functional_basis 2\n2 0\n0 1 0 1p0\n1 1 1 1p1\n");
        write(sdp_path / "frame/DONE", "");
        for(const auto name : {"x_0", "X_matrix_0"})
          write(start / (name + std::string(".txt")), "1 1\n1\n");
        // No binary number is equal to these
        write(start / "Y_matrix_0.txt", "1 1\n0.9\n");
        write(start / "y.txt", "1 1\n3.1\n");
      }
    if(has_factors)
      write_factor("4");
    mpi::Barrier(mpi::COMM_WORLD);

    Loaded_SDP problem(env, sdp_path, parameters);
    write_factor("7");
    parameters.solver.max_iterations = 0;
    parameters.solver.find_dual_feasible = true;
    parameters.solver.checkpoint_in = start;
    parameters.solver.checkpoint_out = temp.path / "ck";
    const auto solution = solve(env, problem, parameters);
    CHECK(solution.terminate_reason
          == SDP_Solver_Terminate_Reason::DualFeasible);
    mpi::Barrier(mpi::COMM_WORLD);
    const auto original_basis = temp.path / "ck/home";
    CHECK(fs::exists(temp.path / "ck/checkpoint.json"));
    REQUIRE(fs::exists(original_basis) == has_factors);

    {
      INFO("y is in the original basis, the solver has it in the other one");
      parameters.solver.checkpoint_in.clear();
      parameters.solver.checkpoint_out.clear();
      const auto unchanged = solve(env, problem, parameters, solution.copy());
      CHECK(unchanged.y == solution.y);
      CHECK(unchanged.dual_objective == solution.dual_objective);
      auto changed = solution.copy();
      changed.y.at(0) += BigFloat(1);
      CHECK_THROWS_WITH(
        solve(env, problem, parameters, std::move(changed)),
        Catch::Matchers::ContainsSubstring("warm_start.y was changed"));
      auto wrong = solution.copy();
      wrong.y.clear();
      CHECK_THROWS_WITH(
        solve(env, problem, parameters, std::move(wrong)),
        Catch::Matchers::ContainsSubstring("warm_start.y has length 0"));
    }

    if(has_factors)
      {
        if(mpi::Rank() == 0)
          {
            fs::remove_all(sdp_path / "frame");
            std::ofstream(sdp_path / "control.json") << R"({"num_blocks": 1})";
            std::ofstream(sdp_path / "objectives.json")
              << R"({"b": ["0.5"], "constant": "0"})";
            std::ofstream(sdp_path / "block_data_0.json")
              << R"({"B": [["0.125"]], "c": ["1"],
                     "bilinear_bases_even": [["1"]],
                     "bilinear_bases_odd": []})";
          }
        mpi::Barrier(mpi::COMM_WORLD);
        parameters.solver.checkpoint_in = original_basis;
        parameters.solver.checkpoint_out.clear();
        const auto original = solve(env, sdp_path, parameters);
        CHECK(original.terminate_reason
              == SDP_Solver_Terminate_Reason::DualFeasible);
        DIFF(original.y.at(0), BigFloat("6.2", 10));
        if(mpi::Rank() == 0)
          DIFF(original.x(0).Get(0, 0), BigFloat(4));
      }
  }

  SECTION("rows of a matrix of constants combined")
  {
    INFO("maximize y with M = [[2, 0], [0, 8]] - 2 y >= 0, whose rows are "
         "written with a factor 1/2. Then only M_11 >= 0, in two ways, then M "
         "again.");
    const auto sdp_path = temp.path / "sdp";
    if(mpi::Rank() == 0)
      {
        fs::create_directories(sdp_path);
        const auto write
          = [&](const std::string &name, const std::string &text) {
              std::ofstream(sdp_path / name) << text;
            };
        const std::string block
          = R"("file": "pmp.json", "scale_log2": 1, "start_measure": "")";
        write(
          "control.json",
          R"({"num_blocks": 2, "problem": {"version": 1, "sdp": "",
                  "points": "", "frame": "", "eliminated": -1, "blocks": [
                  {"label": "line", "dim": 1, "num_points": 2, "position": 0, )"
            + block
            + R"(}, {"label": "M", "dim": 2, "num_points": 1, "position": 1,
                  )"
            + block + "}]}}");
        write("objectives.json", R"({"b": ["1"], "constant": "0"})");
        write("block_info_0.json", R"({"dim": 1, "num_points": 2})");
        // 100 - y >= 0
        write("block_data_0.json",
              R"({"B": [["1"], ["1"]], "c": ["100", "100"],
                  "bilinear_bases_even": [["1", "1"]],
                  "bilinear_bases_odd": [["1", "2"]]})");
        write("block_info_1.json", R"({"dim": 2, "num_points": 1})");
        write("pmp_info.json",
              R"([{"index":0},{"index":1,"sampleScalings":["0.5"]}])");
        // The basis isn't 1
        write("block_data_1.json",
              R"({"B": [["1"], ["0"], ["1"]], "c": ["1", "0", "4"],
                  "bilinear_bases_even": [["2"]], "bilinear_bases_odd": []})");
      }
    mpi::Barrier(mpi::COMM_WORLD);

    Loaded_SDP problem(env, sdp_path, parameters);
    CHECK_THROWS_WITH(problem.constant_block("N"),
                      Catch::Matchers::ContainsSubstring(
                        "Matrices of constants with a label: M"));
    CHECK_THROWS_WITH(problem.constant_block("line"),
                      Catch::Matchers::ContainsSubstring("isn't constant"));
    CHECK_THROWS(problem.constant_block(""));
    const auto block = problem.constant_block("M");
    CHECK(block.index == 1);
    CHECK(block.dim == 2);
    CHECK(block.sample_weight == BigFloat("0.5"));

    const auto matrix = [](const std::vector<std::vector<int>> &rows) {
      Matrix result(rows.size(), rows.size());
      for(size_t p = 0; p < rows.size(); ++p)
        for(size_t q = 0; q < rows.size(); ++q)
          result.Set(p, q, rows[p][q]);
      return result;
    };
    struct Case
    {
      std::vector<std::vector<int>> coefficients;
      int y;
    };
    const std::vector<Case> cases{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, 1},
                                  {{{0, 0, 1}, {0, 0, 0}, {0, 0, 1}}, 4},
                                  {{{0, 0, 3}, {0, 0, 0}, {0, 0, 0}}, 4},
                                  {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, 1}};
    CHECK_THROWS(problem.combine_rows(block, matrix({{1}})));
    for(const auto &[coefficients, y] : cases)
      {
        CAPTURE(y);
        const auto T = matrix(coefficients);
        const auto scale = problem.combine_rows(block, T);
        const auto solution = solve(env, problem, parameters);
        CHECK(solution.terminate_reason
              == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
        const BigFloat small("1e-25", 10);
        const auto is_near = [&](const BigFloat &a, const BigFloat &b) {
          return Abs(a - b) < small;
        };
        CHECK(is_near(solution.y.at(0), y));
        const auto [c_minus_By, X] = problem.values(block, solution);
        CHECK(is_near(c_minus_By.Get(0, 0), 1 - y));
        CHECK(is_near(c_minus_By.Get(1, 0), 0));
        CHECK(is_near(c_minus_By.Get(2, 0), 4 - y));
        // B^T x = 1 with the rows of the solve
        BigFloat sum = 0;
        for(int p : {0, 2})
          for(int q : {0, 2})
            sum += X.Get(p, 0) * T.Get(p, q);
        CHECK(is_near(sum * power_of_2(scale.exponent), 1));
        CHECK(solution.primal_error < small);
        CHECK(solution.dual_error < small);
      }
  }

  SECTION("clear both reports before checkpoint setup")
  {
    INFO("It must not look like the result of a call that fails.");
    parameters.out_directory = temp.path / "out";
    if(mpi::Rank() == 0)
      {
        fs::create_directories(parameters.out_directory);
        std::ofstream(parameters.out_directory / "out.json") << "{}";
        std::ofstream(parameters.out_directory / "out.txt") << "old";
        std::ofstream(temp.path / "occupied") << "unrelated";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    parameters.solver.checkpoint_out = temp.path / "occupied";
    CHECK_THROWS(solve(env, end_to_end_sdp("1d"), parameters));
    CHECK(!fs::exists(parameters.out_directory / "out.txt"));
    CHECK(!fs::exists(parameters.out_directory / "out.json"));
  }

  SECTION("checkpoint directory")
  {
    auto &directory = parameters.solver.checkpoint_out = temp.path / "ck";
    SECTION("an existing file is not an interrupted write of this solve")
    {
      const auto name = GENERATE("checkpoint_1_0", "checkpoint_new.json");
      if(mpi::Rank() == 0)
        {
          fs::create_directory(directory);
          std::ofstream(directory / name) << "unrelated";
        }
      mpi::Barrier(mpi::COMM_WORLD);
      parameters.solver.max_iterations = 2;
      const auto path = end_to_end_sdp("1d");
      solve(env, path, parameters);
      parameters.solver.checkpoint_in = directory;
      parameters.require_initial_checkpoint = true;
      solve(env, path, parameters);
      CHECK(fs::file_size(directory / name) == 9);
    }
    SECTION("a link to nowhere")
    {
      INFO("The solve must fail before it reads the SDP.");
      if(mpi::Rank() == 0)
        fs::create_directory_symlink(temp.path / "missing", directory);
      mpi::Barrier(mpi::COMM_WORLD);
      CHECK_THROWS_WITH(
        solve(env, temp.path / "no sdp", parameters),
        Catch::Matchers::ContainsSubstring("Creating checkpoint directory"));
    }
    SECTION("a link")
    {
      if(mpi::Rank() == 0)
        {
          fs::create_directory(temp.path / "real");
          fs::create_directory_symlink(temp.path / "real", directory);
        }
      mpi::Barrier(mpi::COMM_WORLD);
      parameters.solver.max_iterations = 2;
      solve(env, end_to_end_sdp("1d"), parameters);
      CHECK(fs::exists(temp.path / "real" / "checkpoint.json"));
    }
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
    mpi::Barrier(mpi::COMM_WORLD);
    if(mpi::Rank() == 0)
      check_column(solution.x, parameters.out_directory / "x.txt");
  }

  SECTION("no objective")
  {
    INFO("Is there a number from `low` to `high`? The other side's equation, "
         "x_1 = x_2, holds after one step in any case. That is an answer only "
         "with the right sign of its objective.");
    struct Interval
    {
      const char *low, *high;
      bool is_empty;
    };
    const std::vector<Interval> intervals{{"1001", "1000", true},
                                          {"1000", "1001", false},
                                          {"1", "0.999", true},
                                          {"1", "1.001", false},
                                          {"1", "100", false}};
    const auto write = [&](const fs::path &path, const std::string &text) {
      std::ofstream(path) << text;
    };
    // y - low >= 0 and high - y >= 0
    const auto write_sdp = [&](const fs::path &path, const Interval &i,
                               const std::string &constant) {
      fs::create_directories(path);
      write(path / "control.json", R"({"num_blocks": 2})");
      write(path / "objectives.json",
            R"({"b": ["0"], "constant": ")" + constant + R"("})");
      const std::string low = i.low, high = i.high;
      for(const auto &[block, B, c] :
          {std::tuple("0", "-1", "-" + low), std::tuple("1", "1", high)})
        {
          const std::string end = std::string(block) + ".json";
          write(path / ("block_info_" + end),
                R"({"dim": 1, "num_points": 1})");
          write(path / ("block_data_" + end),
                R"({"B": [[")" + std::string(B) + R"("]], "c": [")" + c
                  + R"("], "bilinear_bases_even": [["1"]],
                       "bilinear_bases_odd": []})");
        }
    };
    // c = 0: maximize y with sign * y >= 0
    const auto write_sdp_without_c
      = [&](const fs::path &path, const int sign) {
          fs::create_directories(path);
          write(path / "control.json", R"({"num_blocks": 1})");
          write(path / "objectives.json", R"({"b": ["1"], "constant": "3"})");
          write(path / "block_info_0.json", R"({"dim": 1, "num_points": 1})");
          write(path / "block_data_0.json",
                R"({"B": [[")" + std::to_string(-sign)
                  + R"("]], "c": ["0"], "bilinear_bases_even": [["1"]],
                 "bilinear_bases_odd": []})");
        };
    // The same for x in SDPA's format
    const auto write_sdpa = [&](const fs::path &path, const Interval &i) {
      write(path, "1\n1\n2\n0\n0 1 1 1 " + std::string(i.low) + "\n0 1 2 2 -"
                    + i.high + "\n1 1 1 1 1\n1 1 2 2 -1\n");
    };
    // Y_11, Y_22 >= 0 with Y_11 = 1000 Y_22 and the given sum. F_0 = 0
    const auto write_sdpa_dual = [&](const fs::path &path, const int sum) {
      write(path, "2\n1\n2\n" + std::to_string(sum)
                    + " 0\n1 1 1 1 1\n1 1 2 2 1\n2 1 1 1 1\n2 1 2 2 "
                      "-1000\n");
    };
    parameters.solver.detect_primal_feasible_jump = true;
    parameters.solver.detect_dual_feasible_jump = true;
    const auto primal_jump
      = SDP_Solver_Terminate_Reason::PrimalFeasibleJumpDetected;
    const auto dual_jump
      = SDP_Solver_Terminate_Reason::DualFeasibleJumpDetected;
    const auto set_scale = [&](const BigFloat &scale) {
      parameters.solver.initial_matrix_scale_primal = scale;
      parameters.solver.initial_matrix_scale_dual = scale;
    };
    // The answer doesn't depend on it
    const std::vector<std::string> constants{"3", "1e30", "-1e30"};
    const auto sdp_path
      = [&](const size_t i, const std::string &constant = "3") {
          return temp.path / ("sdp" + std::to_string(i) + "_" + constant);
        };
    const auto sdpa_path = [&](const size_t i) {
      return temp.path / (std::to_string(i) + ".dat-s");
    };
    if(mpi::Rank() == 0)
      {
        for(size_t i = 0; i < intervals.size(); ++i)
          {
            for(const auto &constant : constants)
              write_sdp(sdp_path(i, constant), intervals[i], constant);
            write_sdpa(sdpa_path(i), intervals[i]);
          }
        write_sdp_without_c(temp.path / "y above 0", 1);
        write_sdp_without_c(temp.path / "y below 0", -1);
        write_sdpa_dual(temp.path / "dual.dat-s", 1);
        write_sdpa_dual(temp.path / "no dual.dat-s", -1);
      }
    mpi::Barrier(mpi::COMM_WORLD);

    const auto check = [&](const Solution &solution, const Interval &i,
                           const std::string &constant = "3") {
      CAPTURE(i.low, i.high, constant);
      if(i.is_empty)
        {
          CHECK(solution.terminate_reason == primal_jump);
          CHECK(solution.primal_objective < BigFloat(constant, 10));
        }
      else
        {
          // The solver can also reach an optimum, 0 = 0, without a full step
          CHECK((solution.terminate_reason == dual_jump
                 || solution.terminate_reason
                      == SDP_Solver_Terminate_Reason::PrimalDualOptimal));
          CHECK((solution.y.at(0) > BigFloat(i.low, 10)
                 && solution.y.at(0) < BigFloat(i.high, 10)));
        }
    };
    for(const auto scale : {"1e20", "1e5", "1"})
      {
        CAPTURE(scale);
        set_scale(BigFloat(scale, 10));
        for(size_t i = 0; i < intervals.size(); ++i)
          {
            // The first one is far below all rounding errors
            for(const auto threshold : {"1e-200", "1e-30"})
              for(const auto &constant : constants)
                {
                  CAPTURE(threshold);
                  parameters.solver.primal_error_threshold
                    = parameters.solver.dual_error_threshold
                    = BigFloat(threshold, 10);
                  check(solve(env, sdp_path(i, constant), parameters),
                        intervals[i], constant);
                }
            const auto sdpa = Sdpa::solve(env, sdpa_path(i), parameters);
            CAPTURE(i);
            CHECK(sdpa.terminate_reason
                  == (intervals[i].is_empty ? dual_jump : primal_jump));
          }
        CHECK(Sdpa::solve(env, temp.path / "dual.dat-s", parameters)
                .terminate_reason
              == dual_jump);
        CHECK(Sdpa::solve(env, temp.path / "no dual.dat-s", parameters)
                .terminate_reason
              == primal_jump);
        // With this scale mu is tiny at the end. From there a warm start can
        // diverge, and end without an answer
        if(BigFloat(scale, 10) == BigFloat(1))
          continue;
        INFO("From the state of each other one");
        for(size_t i = 0; i < intervals.size(); ++i)
          for(size_t j = 0; j < intervals.size(); ++j)
            {
              CAPTURE(i, j);
              auto start = solve(env, sdp_path(i), parameters);
              check(solve(env, sdp_path(j), parameters, std::move(start)),
                    intervals[j]);
            }
      }

    INFO("c = 0: any y with the right sign is dual feasible. That is an "
         "answer, 'there is no primal solution', only if the objective is "
         "positive.");
    {
      // Both steps are full. At x = X = 1, y = -1/2, Y = 1/2 only the
      // primal jump answers the question. A dual certificate needs y > 0.
      set_scale(BigFloat(1));
      auto one = parameters;
      one.solver.infeasible_centering_parameter = BigFloat("0.5", 10);
      one.solver.max_iterations = 1;
      const auto path = temp.path / "y below 0";
      CHECK(solve(env, path, one).terminate_reason == primal_jump);
      one.solver.detect_primal_feasible_jump = false;
      CHECK(solve(env, path, one).terminate_reason
            == SDP_Solver_Terminate_Reason::MaxIterationsExceeded);
    }
    parameters.solver.detect_primal_feasible_jump = false;
    for(const auto scale : {"1e20", "1e5", "1"})
      {
        CAPTURE(scale);
        set_scale(BigFloat(scale, 10));
        const auto unbounded = solve(env, temp.path / "y above 0", parameters);
        CHECK(unbounded.terminate_reason == dual_jump);
        CHECK(unbounded.dual_objective > BigFloat(3));
        const auto optimal = solve(env, temp.path / "y below 0", parameters);
        CHECK(optimal.terminate_reason
              == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
      }
  }

  SECTION("SDPA text state")
  {
    const auto sdp_path = fs::absolute("test/data/SDPLIB/data/hinf1.dat-s");
    const auto out = parameters.out_directory = temp.path / "out";
    const auto mark = out / "problem.json";
    parameters.solver.max_iterations = 4;
    parameters.write_solution = Write_Solution("x,X,Y");
    const auto first = Sdpa::solve(env, sdp_path, parameters);
    CHECK(!fs::exists(mark));

    auto from_text = parameters;
    from_text.out_directory.clear();
    from_text.solver.checkpoint_in = out;
    from_text.require_initial_checkpoint = true;
    from_text.solver.max_iterations = 0;
    CHECK(Sdpa::solve(env, sdp_path, from_text).x == first.x);

    INFO("Another solve writes only its x, beside the older X and Y.");
    parameters.write_solution = Write_Solution("x");
    parameters.solver.max_iterations = 2;
    Sdpa::solve(env, sdp_path, parameters);
    CHECK(fs::exists(mark));
    CHECK_THROWS_WITH(
      Sdpa::solve(env, sdp_path, from_text),
      Catch::Matchers::ContainsSubstring("are not a complete state"));

    INFO("Without X and Y the files can't be taken for a state.");
    parameters.out_directory = temp.path / "only x";
    Sdpa::solve(env, sdp_path, parameters);
    CHECK(!fs::exists(parameters.out_directory / "problem.json"));

    INFO("A solve that writes all files makes the state complete again.");
    parameters.out_directory = out;
    parameters.write_solution = Write_Solution("x,X,Y");
    const auto last = Sdpa::solve(env, sdp_path, parameters);
    CHECK(!fs::exists(mark));
    CHECK(Sdpa::solve(env, sdp_path, from_text).x == last.x);

    // A run that is stopped leaves what begin_text_state() has written
    if(mpi::Rank() == 0)
      std::ofstream(mark) << "{\"problem\": null}\n";
    mpi::Barrier(mpi::COMM_WORLD);
    CHECK_THROWS_WITH(
      Sdpa::solve(env, sdp_path, from_text),
      Catch::Matchers::ContainsSubstring("are not a complete state"));
  }

  SECTION("SDPA warm start")
  {
    const auto sdp_path = fs::absolute("test/data/SDPLIB/data/hinf1.dat-s");
    parameters.solver.max_iterations = 4;
    parameters.solver.checkpoint_out = temp.path / "ck";
    auto first = Sdpa::solve(env, sdp_path, parameters);
    const auto first_objective = first.primal_objective;
    auto required = parameters;
    required.require_initial_checkpoint = true;
    CHECK_THROWS_WITH(
      Sdpa::solve(env, sdp_path, required, first.copy()),
      Catch::Matchers::ContainsSubstring("require_initial_checkpoint"));
    auto from_checkpoint = parameters;
    from_checkpoint.solver.checkpoint_out.clear();
    from_checkpoint.solver.checkpoint_in = temp.path / "ck";
    from_checkpoint.require_initial_checkpoint = true;
    const auto expected = Sdpa::solve(env, sdp_path, from_checkpoint);
    parameters.solver.checkpoint_out.clear();
    const auto from_copy
      = Sdpa::solve(env, sdp_path, parameters, first.copy());
    auto second = Sdpa::solve(env, sdp_path, parameters, std::move(first));
    CHECK(from_copy.x == second.x);
    CHECK(from_copy.primal_objective == second.primal_objective);
    CHECK(second.num_iterations == expected.num_iterations);
    CHECK(second.primal_objective != first_objective);
    DIFF_PREC(second.primal_objective, expected.primal_objective, -1);
    DIFF_PREC(second.x, expected.x, -1);

    // The caller can change x
    auto no_steps = parameters;
    no_steps.solver.max_iterations = 0;
    const auto unchanged = Sdpa::solve(env, sdp_path, no_steps, second.copy());
    CHECK(unchanged.x == second.x);
    auto changed = second.copy();
    changed.x.back() += BigFloat("0.1", 10);
    const auto from_changed
      = Sdpa::solve(env, sdp_path, no_steps, changed.copy());
    DIFF(from_changed.x, changed.x);
    CHECK(from_changed.primal_error != unchanged.primal_error);
    for(const size_t size :
        {size_t(0), second.x.size() - 1, second.x.size() + 1})
      {
        CAPTURE(size);
        auto wrong = second.copy();
        wrong.x.resize(size);
        CHECK_THROWS_WITH(
          Sdpa::solve(env, sdp_path, parameters, std::move(wrong)),
          Catch::Matchers::ContainsSubstring("warm_start.x has length "
                                             + std::to_string(size)));
      }

    CHECK_THROWS_WITH(
      Sdpa::solve(env, fs::absolute("test/data/SDPLIB/data/control1.dat-s"),
                  parameters, std::move(second)),
      Catch::Matchers::ContainsSubstring(
        "other block sizes or another number of variables"));
  }
}
}

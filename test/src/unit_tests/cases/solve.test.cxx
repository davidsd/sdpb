#include "sdpb/solve/solve.hxx"
#include "sdpb/solve/Solution_Data.hxx"
#include "sdpb/pmp2sdp/Block_File_Format.hxx"
#include "sdpb/sdp_solve/SDP/read_block_data/Block_Data_Parse_Result.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "test_util/diff.hxx"
#include "unit_tests/util/environment.hxx"

#include <boost/property_tree/json_parser.hpp>
#include <catch2/catch_amalgamated.hpp>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <csignal>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

// solve(): the result in memory, which files it writes, an SDP in memory, and
// a warm start.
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

// Copies an SDPA file without comments (.dat-s), with another number of
// variables: leaves out the last ones, or adds some with c_i = 1 and one
// nonzero element of F_i
void write_with_num_variables(const fs::path &input, const size_t new_number,
                              const fs::path &output)
{
  std::ifstream is(input);
  std::ofstream os(output);
  std::string line;
  std::getline(is, line);
  const size_t old_number = std::stoul(line);
  os << new_number << "\n";
  // The number of blocks and their sizes
  for(int i = 0; i < 2; ++i)
    {
      std::getline(is, line);
      os << line << "\n";
    }
  for(size_t i = 0; i < old_number; ++i)
    {
      std::string c;
      is >> c;
      if(i < new_number)
        os << c << " ";
    }
  for(size_t i = old_number; i < new_number; ++i)
    os << "1.0 ";
  os << "\n";
  // <variable> <block> <row> <column> <value>
  size_t variable = 0;
  while(is >> variable && std::getline(is, line))
    if(variable <= new_number)
      os << variable << line << "\n";
  for(size_t i = old_number + 1; i <= new_number; ++i)
    os << i << " 1 1 1 1.0\n";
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
    return blocks.at(i);
  }

  std::vector<SDP_Block_Size> sizes;
  SDP_Objective sdp_objective;
  std::vector<SDP_Block> blocks;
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

    // The only block belongs to one process
    const size_t num_blocks = solution.block_indices().size();
    CHECK(mpi::AllReduce(num_blocks, mpi::SUM) == 1);
    if(num_blocks == 1)
      {
        CHECK(solution.block_indices().at(0) == 0);
        CHECK(solution.X(0, 0).Height() == solution.Y(0, 0).Height());
        CHECK(solution.X(0, 0).Height() > 0);
        CHECK(solution.X(0, 1).Height() == solution.Y(0, 1).Height());
        mpi::Barrier(mpi::COMM_WORLD);
        check_column(to_vector(solution.x(0)),
                     parameters.out_directory / "x_0.txt");
      }
    else
      mpi::Barrier(mpi::COMM_WORLD);

    CHECK(solution.z.has_value() == (mpi::Rank() == 0));
    mpi::Barrier(mpi::COMM_WORLD);
    if(mpi::Rank() == 0)
      {
        const auto out = parameters.out_directory;
        check_column(solution.y, out / "y.txt");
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

  SECTION("checkpoint of another precision")
  {
    INFO("All ranks throw. The precision of this process can't change, so "
         "change the number in checkpoint.json.");
    const auto sdp_path = end_to_end_sdp("1d");
    parameters.solver.max_iterations = 2;
    parameters.solver.checkpoint_out = temp.path / "ck";
    solve(env, sdp_path, parameters);
    parameters.solver.checkpoint_in = temp.path / "ck";
    parameters.solver.checkpoint_out.clear();
    parameters.require_initial_checkpoint = true;

    const auto change_metadata = [&](const auto &change) {
      mpi::Barrier(mpi::COMM_WORLD);
      if(mpi::Rank() == 0)
        {
          const auto path = (temp.path / "ck" / "checkpoint.json").string();
          boost::property_tree::ptree tree;
          read_json(path, tree);
          change(tree);
          write_json(path, tree);
        }
      mpi::Barrier(mpi::COMM_WORLD);
    };
    const auto change_options = [&](const auto &change) {
      change_metadata([&](auto &tree) { change(tree.get_child("options")); });
    };
    change_options([](auto &options) { options.put("precision_actual", 64); });
    CHECK_THROWS_WITH(
      solve(env, sdp_path, parameters),
      Catch::Matchers::ContainsSubstring("was written with precision 64"));
    // Without the number, there is no check
    change_options([](auto &options) { options.erase("precision_actual"); });
    CHECK_NOTHROW(solve(env, sdp_path, parameters));
    change_metadata([](boost::property_tree::ptree &tree) {
      tree.put("backup", tree.get<int>("current"));
    });
    CHECK_THROWS_WITH(
      solve(env, sdp_path, parameters),
      Catch::Matchers::ContainsSubstring("Current and backup checkpoint"));
  }

  SECTION("binary checkpoint that can't be read or written")
  {
    INFO("All ranks throw, also if only the last one fails.");
    const auto sdp_path = end_to_end_sdp("1d-constraints");
    const auto checkpoint = temp.path / "ck";
    const auto file_of_rank = [&](const int rank) {
      return checkpoint / ("checkpoint_1_" + std::to_string(rank));
    };
    const bool is_last_rank = mpi::Rank() == mpi::Size() - 1;
    parameters.solver.max_iterations = 2;
    parameters.solver.checkpoint_out = checkpoint;

    SECTION("write")
    {
      // A folder in place of the file
      if(is_last_rank)
        fs::create_directories(file_of_rank(mpi::Rank()));
      mpi::Barrier(mpi::COMM_WORLD);
      CHECK_THROWS_WITH(
        solve(env, sdp_path, parameters),
        Catch::Matchers::ContainsSubstring("Exceeded max retries"));
      CHECK(!fs::exists(checkpoint / "checkpoint.json"));
    }
    SECTION("read")
    {
      solve(env, sdp_path, parameters);
      parameters.solver.checkpoint_in = checkpoint;
      parameters.solver.checkpoint_out.clear();
      std::string error;
      mpi::Barrier(mpi::COMM_WORLD);
      SECTION("too short")
      {
        const auto file = file_of_rank(mpi::Rank());
        if(is_last_rank)
          fs::resize_file(file, fs::file_size(file) - 1);
        error = "Corrupted binary checkpoint file";
      }
      SECTION("earlier version")
      {
        // Its files had no header. It often ran with more processes
        const auto file = file_of_rank(mpi::Rank());
        std::ifstream is(file, std::ios::binary);
        std::string header;
        std::getline(is, header);
        const std::string matrices{std::istreambuf_iterator<char>(is), {}};
        is.close();
        std::ofstream(file, std::ios::binary) << matrices;
        if(is_last_rank)
          std::ofstream(file_of_rank(mpi::Size())) << matrices;
        error = "can't read this binary checkpoint";
      }
      mpi::Barrier(mpi::COMM_WORLD);
      CHECK_THROWS_WITH(solve(env, sdp_path, parameters),
                        Catch::Matchers::ContainsSubstring(error));
    }
    mpi::Barrier(mpi::COMM_WORLD);
  }

  SECTION("SIGTERM")
  {
    INFO("solve() returns, after it has written the result and a checkpoint.");
    parameters.no_final_checkpoint = true;
    parameters.solver.checkpoint_out = temp.path / "ck";
    parameters.out_directory = temp.path / "out";
    const Environment sigterm_env(0, nullptr, Sigterm_Handling::stop_solver);
    // One rank is enough
    if(mpi::Rank() == mpi::Size() - 1)
      std::raise(SIGTERM);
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
    CHECK(source.read_calls == solution.block_indices().size());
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
    INFO("All ranks throw, also those without the block.");
    Memory_Source source(end_to_end_sdp("1d"));
    auto &block = source.blocks.at(0);
    std::string error;
    // Not `if(...) return` in the sections: Catch2 would skip those after them
    if(mpi::Size() > 1)
      {
        error = "differ between ranks";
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

  SECTION("warm start")
  {
    INFO("A Solution starts a solve as a binary checkpoint does.");
    const std::string name
      = GENERATE("1d", "1d-constraints", "dfibo-0-0-j=3-c=3.0000-d=3-s=6");
    CAPTURE(name);
    const auto sdp_path = end_to_end_sdp(name);
    const Memory_Source source(sdp_path);
    parameters.solver.max_iterations = 4;
    parameters.solver.checkpoint_out = temp.path / "ck";
    std::optional<Solution> first(solve(env, sdp_path, parameters));

    auto from_checkpoint = parameters;
    from_checkpoint.solver.checkpoint_out.clear();
    from_checkpoint.solver.checkpoint_in = temp.path / "ck";
    from_checkpoint.require_initial_checkpoint = true;
    const auto expected = solve(env, sdp_path, from_checkpoint);
    CHECK(expected.primal_objective != first->primal_objective);

    parameters.solver.checkpoint_out.clear();
    const auto y = first->y;
    const auto second = solve(env, source, parameters, &*first);
    // The first one isn't changed: again
    CHECK(first->y == y);
    const auto third = solve(env, sdp_path, parameters, &*first);
    // A result doesn't need the one it started from
    first.reset();
    for(const auto *solution : {&second, &third})
      {
        check_equal(*solution, expected);
        check_equal_blocks(*solution, expected);
      }
  }

  SECTION("checkpoint of a warm start")
  {
    INFO("A solve can restart from it.");
    const auto sdp_path = end_to_end_sdp("dfibo-0-0-j=3-c=3.0000-d=3-s=6");
    parameters.solver.max_iterations = 2;
    const auto first = solve(env, sdp_path, parameters);
    auto with_checkpoint = parameters;
    with_checkpoint.solver.checkpoint_out = temp.path / "ck";
    const auto second = solve(env, sdp_path, with_checkpoint, &first);

    auto from_checkpoint = parameters;
    from_checkpoint.solver.checkpoint_in = temp.path / "ck";
    from_checkpoint.require_initial_checkpoint = true;
    const auto restarted = solve(env, sdp_path, from_checkpoint);
    const auto expected = solve(env, sdp_path, parameters, &second);
    check_equal(restarted, expected);
    check_equal_blocks(restarted, expected);
  }

  SECTION("normalization is zero")
  {
    INFO("solve() fails before the solve, not when it computes z.");
    const auto sdp_path = temp.path / "sdp";
    if(mpi::Rank() == 0)
      {
        fs::copy(end_to_end_sdp("1d"), sdp_path);
        std::ofstream(sdp_path / "normalization.json")
          << R"({"normalization": ["0", "0"]})";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    // On all ranks, though only rank 0 reads it
    CHECK_THROWS_WITH(
      solve(env, sdp_path, parameters),
      Catch::Matchers::ContainsSubstring("normalization is zero"));
  }

  SECTION("old out.json")
  {
    INFO("It must not look like the result of a call that fails.");
    parameters.out_directory = temp.path / "out";
    if(mpi::Rank() == 0)
      {
        fs::create_directories(parameters.out_directory);
        std::ofstream(parameters.out_directory / "out.json") << "{}";
      }
    mpi::Barrier(mpi::COMM_WORLD);
    Memory_Source source(end_to_end_sdp("1d"));
    source.sizes.clear();
    CHECK_THROWS(solve(env, source, parameters));
    mpi::Barrier(mpi::COMM_WORLD);
    CHECK(!fs::exists(parameters.out_directory / "out.json"));
  }

  SECTION("z without normalization")
  {
    INFO("write_solution has no effect without out_directory.");
    Memory_Source source(end_to_end_sdp("1d"));
    source.sdp_objective.normalization.reset();
    parameters.solver.max_iterations = 1;
    parameters.write_solution = Write_Solution("z");
    CHECK(!solve(env, source, parameters).z.has_value());
    parameters.out_directory = temp.path / "out";
    CHECK_THROWS_WITH(solve(env, source, parameters),
                      Catch::Matchers::ContainsSubstring(
                        "Please provide SDP with valid normalization.json"));
  }

  SECTION("warm start for another SDP")
  {
    INFO("From a solution with a large duality gap, fewer iterations than "
         "anew. An optimal solution can be a worse start than none.");
    Memory_Source source(end_to_end_sdp("1d"));
    auto first_parameters = parameters;
    first_parameters.solver.duality_gap_threshold = BigFloat("1e-2", 10);
    const auto first = solve(env, source, first_parameters);
    for(auto &block : source.blocks)
      for(size_t p = 0; p < block.c.size(); ++p)
        block.c[p] *= BigFloat(1) + BigFloat("1e-4", 10) * (p % 3);
    const auto expected = solve(env, source, parameters);
    const auto second = solve(env, source, parameters, &first);
    for(const auto *solution : {&expected, &second})
      CHECK(solution->terminate_reason
            == SDP_Solver_Terminate_Reason::PrimalDualOptimal);
    CHECK(second.num_iterations < expected.num_iterations / 2);
    DIFF_PREC(second.dual_objective, expected.dual_objective, 60);
  }

  SECTION("invalid warm start")
  {
    parameters.solver.max_iterations = 1;
    Memory_Source source(end_to_end_sdp("1d"));
    auto start = solve(env, source, parameters);
    SECTION("precision of the saved matrices")
    {
      auto data = std::make_unique<Solution_Data>(start.data());
      data->precision = 64;
      Solution other(std::move(data));
      other.y = start.y;
      CHECK_THROWS_WITH(
        solve(env, source, parameters, &other),
        Catch::Matchers::ContainsSubstring("incompatible precision"));
    }
    SECTION("different block ownership")
    {
      auto data = std::make_unique<Solution_Data>(start.data());
      if(mpi::Rank() == 0)
        data->block_info.block_indices.push_back(0);
      Solution other(std::move(data));
      other.y = start.y;
      CHECK_THROWS_WITH(solve(env, source, parameters, &other),
                        Catch::Matchers::ContainsSubstring(
                          "other block sizes or distribution"));
    }
    SECTION("resized y")
    {
      if(mpi::Rank() == 0)
        start.y.clear();
      CHECK_THROWS_WITH(
        solve(env, source, parameters, &start),
        Catch::Matchers::ContainsSubstring("warm_start.y was resized"));
    }
    SECTION("block sizes")
    {
      const std::string error = "solution of an SDP with other block sizes";
      const auto other = end_to_end_sdp("1d-constraints");
      CHECK_THROWS_WITH(solve(env, other, parameters, &start),
                        Catch::Matchers::ContainsSubstring(error));
      const Memory_Source other_source(other);
      CHECK_THROWS_WITH(solve(env, other_source, parameters, &start),
                        Catch::Matchers::ContainsSubstring(error));
    }
    SECTION("N")
    {
      start.y.resize(2);
      source.sdp_objective.b.emplace_back(1);
      source.sdp_objective.normalization.reset();
      auto &B = source.blocks.at(0).B;
      B = Matrix(B.Height(), 2);
      CHECK_THROWS_WITH(solve(env, source, parameters, &start),
                        Catch::Matchers::ContainsSubstring(
                          "warm_start has N=1, the SDP has N=2"));
    }
    SECTION("moved from")
    {
      auto old = solve(env, source, parameters);
      const auto moved = std::move(old);
      CHECK(moved.block_indices() == start.block_indices());
      // NOLINTNEXTLINE(bugprone-use-after-move)
      CHECK_THROWS_WITH(solve(env, source, parameters, &old),
                        Catch::Matchers::ContainsSubstring("moved from"));
      CHECK_THROWS_WITH(old.block_indices(),
                        Catch::Matchers::ContainsSubstring("moved from"));
    }
    SECTION("checkpoint")
    {
      parameters.solver.checkpoint_in = temp.path;
      CHECK_THROWS_WITH(solve(env, source, parameters, &start),
                        Catch::Matchers::ContainsSubstring(
                          "Both warm_start and solver.checkpoint_in="));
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

  SECTION("SDPA warm start")
  {
    const auto sdp_path = fs::absolute("test/data/SDPLIB/data/hinf1.dat-s");
    parameters.solver.max_iterations = 4;
    parameters.solver.checkpoint_out = temp.path / "ck";
    const auto first = Sdpa::solve(env, sdp_path, parameters);
    auto required = parameters;
    required.require_initial_checkpoint = true;
    CHECK_THROWS_WITH(
      Sdpa::solve(env, sdp_path, required, &first),
      Catch::Matchers::ContainsSubstring("require_initial_checkpoint"));
    auto from_checkpoint = parameters;
    from_checkpoint.solver.checkpoint_out.clear();
    from_checkpoint.solver.checkpoint_in = temp.path / "ck";
    from_checkpoint.require_initial_checkpoint = true;
    const auto expected = Sdpa::solve(env, sdp_path, from_checkpoint);
    parameters.solver.checkpoint_out.clear();
    const auto second = Sdpa::solve(env, sdp_path, parameters, &first);
    CHECK(second.num_iterations == expected.num_iterations);
    CHECK(second.primal_objective != first.primal_objective);
    DIFF_PREC(second.primal_objective, expected.primal_objective, -1);
    DIFF_PREC(second.x, expected.x, -1);

    // x is a public member. Each wrong length must be refused.
    auto changed = Sdpa::solve(env, sdp_path, parameters);
    const auto x = changed.x;
    for(const size_t size : {size_t(0), x.size() - 1, x.size() + 1})
      {
        CAPTURE(size);
        changed.x = x;
        changed.x.resize(size);
        CHECK_THROWS_WITH(
          Sdpa::solve(env, sdp_path, parameters, &changed),
          Catch::Matchers::ContainsSubstring("variables x, the SDP has"));
      }

    const std::string error = "other block sizes or another number of "
                              "variables";
    CHECK_THROWS_WITH(
      Sdpa::solve(env, fs::absolute("test/data/SDPLIB/data/control1.dat-s"),
                  parameters, &first),
      Catch::Matchers::ContainsSubstring(error));
    // The same blocks, with one variable less or more than the 13 of hinf1
    for(const size_t num_variables : {12, 14})
      {
        CAPTURE(num_variables);
        const auto other = temp.path / "other.dat-s";
        if(mpi::Rank() == 0)
          write_with_num_variables(sdp_path, num_variables, other);
        mpi::Barrier(mpi::COMM_WORLD);
        CHECK(Sdpa::solve(env, other, parameters).x.size() == num_variables);
        CHECK_THROWS_WITH(Sdpa::solve(env, other, parameters, &first),
                          Catch::Matchers::ContainsSubstring(error));
        mpi::Barrier(mpi::COMM_WORLD);
      }
  }
}
}

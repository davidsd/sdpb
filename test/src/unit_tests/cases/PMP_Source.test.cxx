#include "sdpb/pmp2sdp/pmp2sdp.hxx"
#include "sdpb/pmp_read/File_PMP_Source.hxx"
#include "sdpb/pmp_read/PMP_Source.hxx"
#include "sdpb/pmp_read/pmp_read.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <El.hpp>

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// read_polynomial_matrix_program() over PMP_Source objects made in memory:
// which ranks ask a source for its cost and read it, and where its blocks go.
// Works on any number of ranks (on one node); CTest runs it on 6.
// Checks on one rank before a collective are CHECKs, not REQUIREs: a REQUIRE
// that fails on some ranks only would leave the others waiting.

namespace Sdpb
{
namespace
{
Polynomial polynomial(std::vector<El::BigFloat> coefficients)
{
  Polynomial p;
  p.coefficients = std::move(coefficients);
  return p;
}

// A 1x1 block whose vector is (marker + x, 1): marker tells which block it
// is. With num_poles > 0, its prefactor has poles -1, -2, ..., and
// max_num_poles is not applied to it (a mistake of the source).
Polynomial_Vector_Matrix
marked_block(const size_t marker, const size_t num_poles = 0)
{
  const Polynomial_Vector vector{
    polynomial({El::BigFloat(static_cast<double>(marker)), El::BigFloat(1)}),
    polynomial({El::BigFloat(1)})};
  std::optional<Damped_Rational> prefactor;
  if(num_poles > 0)
    {
      prefactor = Damped_Rational{Boost_Float(1), Boost_Float("0.5"), {}};
      for(size_t pole = 1; pole <= num_poles; ++pole)
        prefactor->poles.emplace_back(-static_cast<double>(pole));
    }
  return Polynomial_Vector_Matrix(
    Simple_Matrix<Polynomial_Vector>({{vector}}), prefactor, std::nullopt,
    std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt);
}

// Blocks first_marker, first_marker + 1, ... and, if has_objective,
// the objective (0, -1) and the normalization (1, 0).
// Records the calls on this rank.
class Test_Source final : public PMP_Source
{
public:
  Test_Source(std::string name, const size_t cost, const size_t num_blocks,
              const size_t first_marker, const bool has_objective)
      : source_name(std::move(name)),
        source_cost(cost),
        num_blocks(num_blocks),
        first_marker(first_marker),
        has_objective(has_objective)
  {}

  [[nodiscard]] std::string name() const override { return source_name; }

  [[nodiscard]] size_t cost() const override
  {
    ++cost_calls;
    if(!cost_error.empty())
      throw std::runtime_error(cost_error);
    return source_cost;
  }

  PMP_Read_Result read(const PMP_Read_Context &context) override
  {
    ++read_calls;
    group_size = context.group.Size();
    // A collective over the group: hangs unless all its ranks are here
    El::mpi::Barrier(context.group);
    if(!error.empty())
      throw std::runtime_error(error);

    PMP_Read_Result result;
    result.num_matrices = num_blocks;
    if(context.group.Rank() == 0)
      result.num_matrices += extra_count_on_rank_0;
    if(has_objective
       && (!objective_on_last_rank_only
           || context.group.Rank() == group_size - 1))
      {
        result.objective = {El::BigFloat(0), El::BigFloat(-1)};
        result.normalization = {El::BigFloat(1), El::BigFloat(0)};
      }
    for(size_t index = 0; index < num_blocks; ++index)
      {
        const int owner = context.owner(index);
        CHECK(owner >= 0);
        CHECK(owner < group_size);
        if((context.owns(index) && !return_no_blocks) || return_all_blocks)
          result.parsed_matrices.emplace(
            index, marked_block(first_marker + index, num_poles));
      }
    return result;
  }

  std::string error;
  std::string cost_error;
  // Give the objective and normalization on one rank of the group, not all
  bool objective_on_last_rank_only = false;
  // Return every block on every rank, owned or not
  bool return_all_blocks = false;
  // Return no blocks at all
  bool return_no_blocks = false;
  // Count this many blocks more on the group's rank 0, without returning them
  size_t extra_count_on_rank_0 = 0;
  // The poles of each block's prefactor (see marked_block())
  size_t num_poles = 0;
  mutable size_t cost_calls = 0;
  size_t read_calls = 0;
  int group_size = 0;

private:
  std::string source_name;
  size_t source_cost;
  size_t num_blocks;
  size_t first_marker;
  bool has_objective;
};

size_t sum_over_ranks(size_t value)
{
  return El::mpi::AllReduce(value, El::mpi::SUM, El::mpi::COMM_WORLD);
}

size_t max_over_ranks(size_t value)
{
  return El::mpi::AllReduce(value, El::mpi::MAX, El::mpi::COMM_WORLD);
}
}

TEST_CASE("PMP_Source")
{
  const auto &env = Test_Util::environment();
  Timers timers(env, Verbosity::none);

  SECTION("costs, groups and owners")
  {
    // Source "a" costs much more than the others: it gets a group of
    // several ranks, if there are three or more.
    // The markers are the blocks' indices in the PMP.
    std::vector<Test_Source *> test_sources;
    std::vector<std::unique_ptr<PMP_Source>> sources;
    const std::vector<std::tuple<std::string, size_t, size_t>> specs{
      {"a", 1000, 3}, {"b", 1, 2}, {"c", 1, 1}, {"d", 1, 1}};
    size_t marker = 0;
    for(const auto &[name, cost, num_blocks] : specs)
      {
        auto source = std::make_unique<Test_Source>(name, cost, num_blocks,
                                                    marker, name == "c");
        marker += num_blocks;
        test_sources.push_back(source.get());
        sources.push_back(std::move(source));
      }
    const size_t num_blocks = marker;

    const auto pmp = read_polynomial_matrix_program(env, sources, -1,
                                                    Verbosity::none, timers);

    for(const auto *source : test_sources)
      {
        CAPTURE(source->name());
        // cost() on one rank only
        REQUIRE(sum_over_ranks(source->cost_calls) == 1);
        // read() once on each rank of the source's group, and nowhere else
        REQUIRE(max_over_ranks(source->read_calls) <= 1);
        const size_t group_size = max_over_ranks(source->group_size);
        REQUIRE(group_size >= 1);
        REQUIRE(sum_over_ranks(source->read_calls) == group_size);
      }
    // Source "a"'s 3 blocks are spread over its group
    const size_t group_size_a = max_over_ranks(test_sources.at(0)->group_size);
    if(El::mpi::Size() >= 3)
      REQUIRE(group_size_a >= 2);
    bool has_block_of_a = false;
    for(const size_t index : pmp.matrix_index_local_to_global)
      has_block_of_a = has_block_of_a || index < 3;
    REQUIRE(sum_over_ranks(has_block_of_a)
            == std::min<size_t>(3, group_size_a));

    REQUIRE(pmp.num_matrices == num_blocks);
    REQUIRE(pmp.objective == std::vector{El::BigFloat(0), El::BigFloat(-1)});
    REQUIRE(pmp.normalization.has_value());
    REQUIRE(pmp.normalization.value()
            == std::vector{El::BigFloat(1), El::BigFloat(0)});

    // Each block is on exactly one rank, with the index of its marker,
    // and its path is its source's name
    std::vector<size_t> count(num_blocks, 0);
    for(size_t i = 0; i < pmp.matrices.size(); ++i)
      {
        const size_t index = pmp.matrix_index_local_to_global.at(i);
        CAPTURE(index);
        CHECK(index < num_blocks);
        ++count.at(index);
        const auto &constant
          = pmp.matrices.at(i).polynomials(0, 0).at(0).coefficients.at(0);
        CHECK(constant == El::BigFloat(static_cast<double>(index)));
        size_t source_index = 0;
        for(size_t first = 0;; ++source_index)
          {
            first += std::get<2>(specs.at(source_index));
            if(index < first)
              break;
          }
        CHECK(pmp.block_paths.at(i) == std::get<0>(specs.at(source_index)));
      }
    El::mpi::AllReduce(count.data(), num_blocks, El::mpi::SUM,
                       El::mpi::COMM_WORLD);
    for(size_t index = 0; index < num_blocks; ++index)
      {
        CAPTURE(index);
        REQUIRE(count.at(index) == 1);
      }
  }

  SECTION("a read error names the source")
  {
    // One source: its group has all ranks (of the one node), so all throw
    auto source = std::make_unique<Test_Source>("broken", 1, 1, 0, true);
    source->error = "the test's error";
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(std::move(source));
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring("Error when reading \"broken\"")
        && Catch::Matchers::ContainsSubstring("the test's error"));
  }

  SECTION("a source that returns a block it doesn't own")
  {
    // One source with 2 blocks, on all ranks: with 2 or more, every rank
    // returns a block of another rank, so all throw
    if(El::mpi::Size() >= 2)
      {
        auto source = std::make_unique<Test_Source>("greedy", 1, 2, 0, true);
        source->return_all_blocks = true;
        std::vector<std::unique_ptr<PMP_Source>> sources;
        sources.push_back(std::move(source));
        REQUIRE_THROWS_WITH(
          read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                         timers),
          Catch::Matchers::ContainsSubstring("Error when reading \"greedy\"")
            && Catch::Matchers::ContainsSubstring("belongs to rank"));
      }
  }

  SECTION("an objective-only source in a group of several ranks")
  {
    // The objective is given on one rank only: the other ranks of "o"'s
    // group return nothing at all
    auto objective = std::make_unique<Test_Source>("o", 1000, 0, 0, true);
    objective->objective_on_last_rank_only = true;
    const auto *o = objective.get();
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(std::move(objective));
    sources.push_back(std::make_unique<Test_Source>("b", 1, 2, 0, false));
    const auto pmp = read_polynomial_matrix_program(env, sources, -1,
                                                    Verbosity::none, timers);
    if(El::mpi::Size() >= 3)
      REQUIRE(max_over_ranks(o->group_size) >= 2);
    REQUIRE(pmp.num_matrices == 2);
    REQUIRE(pmp.objective == std::vector{El::BigFloat(0), El::BigFloat(-1)});
  }

  SECTION("a source that gives nothing")
  {
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(
      std::make_unique<Test_Source>("nothing", 1, 0, 0, false));
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring("Error when reading \"nothing\"")
        && Catch::Matchers::ContainsSubstring("Nothing was read"));
  }

  SECTION("a source that counts a block it doesn't return")
  {
    // One source, on all ranks. Its group's rank 0 counts 3 blocks, the
    // others 2: with 2 or more ranks, the counts differ; on 1 rank,
    // block 2 is missing. Either way all ranks throw.
    auto source = std::make_unique<Test_Source>("short", 1, 2, 0, true);
    source->extra_count_on_rank_0 = 1;
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(std::move(source));
    const auto message
      = El::mpi::Size() == 1
          ? "block 2 of 3 belongs to rank 0 of the group, but is missing"
          : "different numbers of blocks, from 2 to 3";
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring("Error when reading \"short\"")
        && Catch::Matchers::ContainsSubstring(message));
  }

  SECTION("a source that leaves out a block it owns")
  {
    // One source with a block on each rank, which returns none
    auto source
      = std::make_unique<Test_Source>("empty", 1, El::mpi::Size(), 0, true);
    source->return_no_blocks = true;
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(std::move(source));
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring("Error when reading \"empty\"")
        && Catch::Matchers::ContainsSubstring("but is missing there"));
  }

  SECTION("a source that doesn't apply max_num_poles")
  {
    // One source with a block on each rank, each with 2 poles
    auto source
      = std::make_unique<Test_Source>("poles", 1, El::mpi::Size(), 0, true);
    source->num_poles = 2;
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(std::move(source));
    // Without a limit, or with 2 or more poles allowed, it is fine
    REQUIRE(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none, timers)
        .num_matrices
      == static_cast<size_t>(El::mpi::Size()));
    REQUIRE(
      read_polynomial_matrix_program(env, sources, 2, Verbosity::none, timers)
        .num_matrices
      == static_cast<size_t>(El::mpi::Size()));
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, 1, Verbosity::none, timers),
      Catch::Matchers::ContainsSubstring("Error when reading \"poles\"")
        && Catch::Matchers::ContainsSubstring(
          "has 2 poles in its reduced prefactor, more than max_num_poles=1"));
  }

  SECTION("costs that are too large")
  {
    // Without the check, a source may be given to no rank and its blocks lost
    std::vector<std::unique_ptr<PMP_Source>> sources;
    for(const size_t i : {0, 1, 2})
      sources.push_back(std::make_unique<Test_Source>(
        "s" + std::to_string(i), std::numeric_limits<size_t>::max() / 2, 1, i,
        i == 0));
    REQUIRE_THROWS_WITH(read_polynomial_matrix_program(
                          env, sources, -1, Verbosity::none, timers),
                        Catch::Matchers::ContainsSubstring(
                          "costs of the sources are too large"));
  }

  SECTION("no sources")
  {
    const std::vector<std::unique_ptr<PMP_Source>> sources;
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring("no files or other sources"));
  }

  SECTION("a source with an empty name")
  {
    std::vector<std::unique_ptr<PMP_Source>> sources;
    sources.push_back(std::make_unique<Test_Source>("b", 1, 1, 0, true));
    sources.push_back(std::make_unique<Test_Source>("", 1, 1, 1, false));
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring("PMP_Source 1 has an empty name"));
  }

  SECTION("a cost error names the source")
  {
    // cost() of source i is called on rank i only: one failing source per
    // rank, so that all ranks throw
    std::vector<std::unique_ptr<PMP_Source>> sources;
    for(int rank = 0; rank < El::mpi::Size(); ++rank)
      {
        auto source = std::make_unique<Test_Source>(
          "costly_" + std::to_string(rank), 1, 1, rank, rank == 0);
        source->cost_error = "the test's cost error";
        sources.push_back(std::move(source));
      }
    REQUIRE_THROWS_WITH(
      read_polynomial_matrix_program(env, sources, -1, Verbosity::none,
                                     timers),
      Catch::Matchers::ContainsSubstring(
        "Error when computing the cost of \"costly_"
        + std::to_string(El::mpi::Rank()) + "\"")
        && Catch::Matchers::ContainsSubstring("the test's cost error"));
  }

  SECTION("pmp2sdp() refuses another precision")
  {
    // The unit tests run at 768 bits
    Pmp2sdp_Parameters parameters;
    parameters.precision = 512;
    parameters.output_path = "unused";
    const std::vector<std::unique_ptr<PMP_Source>> sources;
    REQUIRE_THROWS_WITH(
      pmp2sdp(env, sources, parameters, timers),
      Catch::Matchers::ContainsSubstring("is not the current precision"));
  }

  SECTION("Pmp2sdp_Parameters::options() keeps the fields' values")
  {
    Pmp2sdp_Parameters parameters;
    parameters.max_num_poles = 7;
    parameters.output_format = Block_File_Format::json;
    parameters.zip = true;
    parameters.verbosity = Verbosity::debug;
    const std::vector<std::string> args{"--output", "sdp", "--precision",
                                        "128"};
    boost::program_options::variables_map variables;
    const auto description = parameters.options();
    boost::program_options::store(
      boost::program_options::command_line_parser(args)
        .options(description)
        .run(),
      variables);
    boost::program_options::notify(variables);
    REQUIRE(parameters.output_path == "sdp");
    REQUIRE(parameters.precision == 128);
    REQUIRE(parameters.max_num_poles == 7);
    REQUIRE(parameters.output_format == Block_File_Format::json);
    REQUIRE(parameters.zip);
    REQUIRE(parameters.verbosity == Verbosity::debug);
  }

  SECTION("pmp_sources_from_files")
  {
    // The files needn't exist: the sources only read them in read()
    const PMP_Source_Factory factory
      = [](const std::filesystem::path &path) -> std::unique_ptr<PMP_Source> {
      if(path.extension() != ".test")
        return nullptr;
      return std::make_unique<Test_Source>("test:" + path.filename().string(),
                                           1, 1, 0, false);
    };
    const auto sources
      = pmp_sources_from_files({"dir/a.test", "dir/b.json"}, factory);
    REQUIRE(sources.size() == 2);
    REQUIRE(dynamic_cast<Test_Source *>(sources.at(0).get()) != nullptr);
    REQUIRE(sources.at(0)->name() == "test:a.test");
    REQUIRE(dynamic_cast<File_PMP_Source *>(sources.at(1).get()) != nullptr);
    REQUIRE(sources.at(1)->name()
            == std::filesystem::weakly_canonical("dir/b.json").string());

    REQUIRE_THROWS_WITH(pmp_sources_from_files({"dir/a.test"}),
                        Catch::Matchers::ContainsSubstring(
                          "Expected .json, .m, or .xml extension"));
    REQUIRE_THROWS_WITH(pmp_sources_from_files({"dir/c.txt"}, factory),
                        Catch::Matchers::ContainsSubstring(
                          "Expected .json, .m, or .xml extension"));
  }
}
}

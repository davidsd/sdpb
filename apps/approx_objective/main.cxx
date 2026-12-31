#include "Approx_Objective.hxx"
#include "Approx_Parameters.hxx"
#include "sdpb/pmp_read/collect_files_on_all_ranks.hxx"
#include "sdpb/sdp_solve/Block_Info/read_block_info.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/optimality.hxx"
#include "sdpb/sdp_solve/SDP_Solver/load_checkpoint/load_text_checkpoint.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"
#include "sdpb/sdpb_util/reserve_standard_output.hxx"
#include "sdpb/solve/launch.hxx"
#include "sdpb/solve/limit_resources.hxx"
#include "sdpb/solve/run_program.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;
namespace
{
// Collective.
Solver_State read_solution(const Approx_Parameters &parameters,
                           const Block_Info &info, const SDP &sdp)
{
  const auto &directory = parameters.solution_dir;
  const auto &indices = info.block_indices;
  const auto sizes = info.psd_matrix_block_sizes();
  const auto matrix_indices
    = parameters.linear_only ? std::vector<size_t>() : indices;
  Solver_State state{Block_Vector(info.schur_block_sizes(), indices),
                     {sizes, matrix_indices},
                     Matrix(sdp.dual_objective_b.Height(), 1),
                     {sizes, matrix_indices},
                     sdp.problem};
  const auto components = parameters.linear_only
                            ? Text_Components::vectors
                            : Text_Components::vectors_and_matrices;
  SDPB_ASSERT(load_text_checkpoint(directory, indices, parameters.verbosity,
                                   state, components),
              "No text solution in ", directory);
  return state;
}

void check_perturbation(const fs::path &path, const Block_Info &info,
                        const SDP &base, const SDP &next)
{
  SDPB_ASSERT_EQUAL(base.dual_objective_b.Height(),
                    next.dual_objective_b.Height(), path);
  if(base.problem && next.problem)
    {
      const auto difference = find_difference(*base.problem, *next.problem);
      SDPB_ASSERT(!difference, path, ": ", difference.value_or(""));
    }
  // Allow the last digits to differ between binary and decimal files.
  const auto tolerance = relative_rounding_error(gmp::Precision());
  for(size_t i = 0; i < base.bilinear_bases.size(); ++i)
    {
      const auto &basis = base.bilinear_bases[i];
      if(!basis.Height())
        continue;
      Matrix difference = next.bilinear_bases.at(i);
      difference -= basis;
      SDPB_ASSERT(MaxAbs(difference) <= tolerance * MaxAbs(basis),
                  "Different bilinear basis in ", path, ", block ",
                  info.block_indices.at(i / 2));
    }
}

void write_objective(Json_PrettyWriter &writer, const fs::path &path,
                     const Approx_Objective &result)
{
  writer.StartObject();
  writer.Key("path");
  writer.String(path.string().c_str());
  writer.Key("objective");
  writer.BigFloat(result.objective);
  writer.Key("d_objective");
  writer.BigFloat(result.d_objective);
  if(result.dd_objective)
    {
      writer.Key("dd_objective");
      writer.BigFloat(*result.dd_objective);
    }
  writer.EndObject();
}

// Collective. Keep one perturbation in memory at a time and publish JSON
// only after the entire list has succeeded.
void approximate_objectives(const Environment &env,
                            const Approx_Parameters &parameters,
                            std::ostream &output)
{
  check_num_threads(env);
  const auto threads = limit_resources(env, parameters.max_memory);
  Timers timers(env, parameters.verbosity);
  const auto paths = collect_files_on_all_ranks({parameters.new_sdp_path});
  SDPB_ASSERT(!paths.empty(), "Empty SDP list: ", parameters.new_sdp_path);
  const auto info
    = Block_Info::create(env, parameters.sdp_path, parameters.verbosity);
  const SDP sdp(parameters.sdp_path, info, timers);
  auto state = read_solution(parameters, info, sdp);
  check_solution(parameters.solution_dir / "out.txt", info, sdp, state,
                 parameters.linear_only, timers);
  std::optional<Schur_Factors> factors;
  if(!parameters.linear_only)
    factors.emplace(env, info, sdp, state, timers, parameters.verbosity);

  std::ostringstream buffer;
  rapidjson::OStreamWrapper stream(buffer);
  Json_PrettyWriter writer(stream);
  writer.StartArray();
  for(const auto &path : paths)
    {
      std::optional<SDP> next;
      rethrow_on_all_processes(BuildString("Reading ", path), [&] {
        std::vector<size_t> dimensions, points;
        read_block_info(path, dimensions, points);
        SDPB_ASSERT(dimensions == info.dimensions && points == info.num_points,
                    "Block sizes differ from --sdp in ", path);
        next.emplace(path, info, timers);
        check_perturbation(path, info, sdp, *next);
      });
      const Approx_Objective result(sdp, *next, state, factors);
      if(mpi::Rank() == 0)
        write_objective(writer, path, result);
    }
  writer.EndArray();
  if(mpi::Rank() == 0)
    {
      SDPB_ASSERT(writer.IsComplete() && buffer.good(),
                  "Cannot format the estimates");
      output << buffer.str() << std::endl;
      SDPB_ASSERT(output.good(), "Cannot write the estimates");
    }
}
}
}

using namespace Sdpb;

int main(int argc, char **argv)
{
  auto output = reserve_standard_output();
  Environment environment(argc, argv);
  return run_program(environment, [&](const Environment &env) {
    const Approx_Parameters parameters(argc, argv, env, output);
    if(!parameters.is_valid())
      return 0;
    Environment::set_precision(parameters.precision);
    if(parameters.verbosity >= Verbosity::debug && mpi::Rank() == 0)
      std::cerr << parameters;
    approximate_objectives(env, parameters, output);
    return 0;
  });
}

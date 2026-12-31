#include "Approx_Objective.hxx"
#include "Approx_Parameters.hxx"
#include "sdpb/pmp_read/collect_files_on_all_ranks.hxx"
#include "sdpb/sdp_solve/Block_Info/read_block_info.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/optimality.hxx"
#include "sdpb/sdp_solve/SDP_Solver/load_checkpoint/load_text_checkpoint.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"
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
                                   state, sdp.working_basis.has_value(),
                                   components),
              "No text solution in ", directory);
  return state;
}

void check_perturbation(const fs::path &path, const Block_Info &info,
                        const SDP &base, const SDP &next)
{
  SDPB_ASSERT_EQUAL(base.dual_objective_b.Height(),
                    next.dual_objective_b.Height(), path);
  SDPB_ASSERT(base.working_basis.has_value() == next.working_basis.has_value()
                && (!base.working_basis
                    || (base.problem && next.problem
                        && !base.problem->working_basis_hash.empty()
                        && base.problem->working_basis_hash
                             == next.problem->working_basis_hash)),
              "Use the same working basis for ", path, " and --sdp");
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

// The new SDP's rows of a block of degree 0 can have another power of 2 than
// those of the base SDP, to which x refers (Problem_Record::Block::scale_log2)
void change_to_scale_of_base(const fs::path &path, const Block_Info &info,
                             const SDP &base, SDP &next)
{
  SDPB_ASSERT(base.problem.has_value() == next.problem.has_value(),
              "Cannot estimate the objective of ", path, ": ",
              base.problem ? "--newSdp" : "--sdp",
              " has no record of its problem, and the other one has. "
              "The units may differ. Write both SDPs with the same version "
              "of pmp2sdp.");
  if(!base.problem)
    {
      if(mpi::Rank() == 0)
        SDPB_PRINT_WARNING(
          "Neither --sdp nor ", path,
          " has a record of its problem. If a block of degree 0 has "
          "different scales in the two SDPs, the estimate may be wrong.");
      return;
    }
  const auto difference
    = find_difference(base.problem.value(), next.problem.value());
  SDPB_ASSERT(!difference, "The solution of --sdp can't be used for ", path,
              ": ", difference.value_or(""));
  for(size_t i = 0; i < info.block_indices.size(); ++i)
    {
      const auto index = info.block_indices[i];
      const auto exponent = next.problem->blocks.at(index).scale_log2
                            - base.problem->blocks.at(index).scale_log2;
      if(exponent == 0)
        continue;
      const auto scale = power_of_2(exponent);
      next.primal_objective_c.blocks[i] *= scale;
      next.free_var_matrix.blocks[i] *= scale;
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
        change_to_scale_of_base(path, info, sdp, *next);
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

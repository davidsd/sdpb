#include "load_binary_checkpoint.hxx"
#include "sdpb/sdp_solve/Block_Info/block_costs.hxx"
#include "sdpb/sdpb_util/block_mapping/distribute_blocks.hxx"
#include "load_text_checkpoint.hxx"
#include "read_text_state_record.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/initial_point.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
// How a saved state relates to the SDP that is solved
struct State_Origin
{
  // For the log. Rank 0
  std::string description;
  // Rank 0
  bool state_has_record = false, sdp_has_record = false;
  // For each block, the power of 2 by which its rows have been divided in
  // the SDP and not yet in the state (Problem_Record::Block::scale_log2)
  std::vector<int64_t> scale_log2;
};

// Rank 0. No record if the state comes from an older SDPB, or there is none
std::optional<Problem_Record> read_state_record(const fs::path &directory)
{
  // As in load_checkpoint(), a binary checkpoint comes before a text one
  if(exists(directory / "checkpoint.json"))
    return read_problem_record(directory / "checkpoint.json");
  return read_text_state_record(directory);
}

// Throws if the state belongs to another problem. Only rank 0 calls
// read_state(), for the state's record. name: of the state, for messages.
// Collective.
template <class Read_State>
State_Origin
check_state_record(const std::string &name, const Read_State &read_state,
                   const std::optional<Problem_Record> &problem,
                   const size_t num_blocks)
{
  State_Origin result;
  result.scale_log2.resize(num_blocks);
  rethrow_on_all_processes("Comparing the state's problem", [&] {
    if(mpi::Rank() != 0)
      return;
    const std::optional<Problem_Record> state = read_state();
    result.state_has_record = state.has_value();
    result.sdp_has_record = problem.has_value();
    if(!state.has_value() || !problem.has_value())
      {
        result.description
          = "neither the state nor the SDP has a record of its problem, only "
            "the sizes were checked";
        return;
      }
    const auto difference = find_difference(state.value(), problem.value());
    SDPB_ASSERT(!difference.has_value(), "The state in ", name,
                " belongs to another problem than the SDP.\n",
                difference.value_or(""), "\nIt was computed with ",
                state->sdp);
    if(has_other_files(state.value(), problem.value()))
      SDPB_PRINT_WARNING(
        "The input files of the state in ", name,
        " have other names than those of the SDP. The state is used as if "
        "the blocks were the same constraints in the same order. Labels for "
        "the matrices in the input would show that.");
    size_t num_scaled = 0;
    for(size_t i = 0; i < num_blocks; ++i)
      {
        result.scale_log2[i]
          = problem->blocks.at(i).scale_log2 - state->blocks.at(i).scale_log2;
        num_scaled += result.scale_log2[i] != 0;
      }
    result.description = "computed with " + state->sdp;
    if(num_scaled > 0)
      result.description += BuildString("; changed to the SDP's scale in ",
                                        num_scaled, " blocks of degree 0");
  });
  mpi::Broadcast(result.scale_log2.data(), num_blocks, 0, mpi::COMM_WORLD);
  return result;
}

// Changes the state to the scale of the SDP, and says where it comes from.
// Throws if only one of them has a record: they were written by different
// programs, whose blocks of degree 0 can differ by a factor like 2^30.
// name: as in check_state_record(). Collective.
void rescale_state(const std::string &name, const State_Origin &origin,
                   const Block_Info &block_info, const Verbosity &verbosity,
                   SDP_Solver &solver)
{
  rethrow_on_all_processes("Comparing the units of the state", [&] {
    SDPB_ASSERT(origin.state_has_record == origin.sdp_has_record,
                "Cannot start from ", name, ": ",
                origin.state_has_record ? "the SDP" : "the state",
                " has no record of its problem, and the other one has. "
                "The units may differ. SDPs created in memory and files "
                "from older programs can lack a record. Write the SDP and "
                "the state with programs of the same version, or start "
                "without a state.");
  });
  // B, c and Y scale with the rows of a block of degree 0, x and X inversely
  for(size_t i = 0; i < block_info.block_indices.size(); ++i)
    {
      const auto exponent = origin.scale_log2.at(block_info.block_indices[i]);
      if(exponent == 0)
        continue;
      const auto primal = power_of_2(exponent), dual = power_of_2(-exponent);
      solver.x.blocks.at(i) *= primal;
      for(const size_t parity : {0, 1})
        {
          solver.X.get_block(i, parity) *= primal;
          solver.Y.get_block(i, parity) *= dual;
        }
    }
  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    Output("Starting from a state: ", origin.description);
}
}

bool SDP_Solver::load_checkpoint(const fs::path &checkpoint_directory,
                                 const Block_Info &block_info,
                                 const Verbosity &verbosity,
                                 const bool &require_initial_checkpoint,
                                 const SDP &sdp)
{
  const auto layout = [&](const size_t processes) {
    return distribute_blocks(block_costs_from_dimensions(block_info.dimensions,
                                                         block_info.num_points,
                                                         y.Height()),
                             processes);
  };
  const auto read_data = [&](Checkpoint_Reader &reader, const int rank) {
    const auto square = [&](const size_t block, const size_t parity) {
      const auto n = block_info.get_psd_matrix_block_size(block, parity);
      return n * n;
    };
    reader.read_blocks(x.blocks, 1, [&](const size_t block, size_t) {
      return block_info.get_schur_block_size(block);
    });
    reader.read_blocks(X.blocks, 2, square);
    reader.read_vector(y, rank);
    reader.read_blocks(Y.blocks, 2, square);
  };
  // An empty path is no directory, not the current one
  if(checkpoint_directory.empty())
    {
      SDPB_ASSERT(
        !require_initial_checkpoint,
        "An initial checkpoint is required, but no directory is given");
      return false;
    }
  const auto origin = check_state_record(
    BuildString(checkpoint_directory),
    [&] { return read_state_record(checkpoint_directory); }, sdp.problem,
    block_info.num_points.size());
  loaded_binary_generation
    = load_binary_checkpoint(checkpoint_directory, block_info.block_indices,
                             layout, verbosity, read_data);
  const bool valid_checkpoint
    = loaded_binary_generation
      || load_text_checkpoint(checkpoint_directory, block_info.block_indices,
                              verbosity, *this, sdp.working_basis.has_value());
  if(!valid_checkpoint && require_initial_checkpoint)
    {
      SDPB_RUNTIME_ERROR("Unable to load checkpoint from directory: ",
                         checkpoint_directory);
    }
  if(!valid_checkpoint)
    return false;

  rescale_state(BuildString(checkpoint_directory), origin, block_info,
                verbosity, *this);
  if(mpi::Rank() == 0 && !origin.sdp_has_record)
    SDPB_PRINT_WARNING(
      "Neither the state in ", checkpoint_directory,
      " nor the SDP has a record of its problem. If they are of two points, "
      "the scale of a block may differ. SDPB can't correct that, and it costs "
      "iterations. A new pmp2sdp and SDPB write the records.");
  return true;
}

void SDP_Solver::check_and_rescale_start(
  const std::optional<Problem_Record> &start_problem,
  const Block_Info &block_info, const Verbosity &verbosity, const SDP &sdp)
{
  SDPB_ASSERT(y.Height() == sdp.dual_objective_b.Height(),
              "warm_start has N=", y.Height(),
              ", the SDP has N=", sdp.dual_objective_b.Height());
  const auto origin = check_state_record(
    "warm_start", [&] { return start_problem; }, sdp.problem,
    block_info.num_points.size());
  // No warning if neither has a record: an SDP in memory never has one
  rescale_state("warm_start", origin, block_info, verbosity, *this);
}
}

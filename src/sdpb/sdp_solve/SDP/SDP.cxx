#include "sdpb/sdp_solve/Block_Info/read_block_info.hxx"
#include "read_normalization.hxx"
#include "read_objectives.hxx"
#include "read_block_data/read_block_data.hxx"
#include "sdpb/sdp_solve/SDP.hxx"

#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>

#include <optional>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
std::vector<int> read_initial_scale_log2(const rapidjson::Value &control,
                                         const Block_Info &block_info)
{
  std::vector<int> result;
  if(!control.HasMember("initial_scale_log2"))
    return result;
  const auto &scales = control["initial_scale_log2"];
  SDPB_ASSERT(scales.IsArray()
                && scales.Size() == block_info.num_points.size(),
              "initial_scale_log2 must give one exponent per block");
  for(const auto &scale : scales.GetArray())
    {
      SDPB_ASSERT(scale.IsInt(), "Expected an integer in initial_scale_log2");
      result.push_back(scale.GetInt());
    }
  return result;
}

std::optional<Problem_Record>
read_checked_problem(const rapidjson::Value &control,
                     const Block_Info &block_info, const fs::path &sdp_path)
{
  auto problem = read_sdp_problem_record(control, sdp_path);
  if(!problem.has_value())
    return problem;
  const auto &blocks = problem->blocks;
  SDPB_ASSERT_EQUAL(blocks.size(), block_info.num_points.size(), sdp_path);
  for(size_t i = 0; i < blocks.size(); ++i)
    SDPB_ASSERT(blocks[i].dim == block_info.dimensions.at(i)
                  && blocks[i].num_points == block_info.num_points.at(i),
                "The record of the problem in control.json has other sizes "
                "than block ",
                i, " of ", sdp_path);
  problem->sdp = fs::absolute(sdp_path).string();
  return problem;
}
}

SDP::SDP(const fs::path &sdp_path, const Block_Info &block_info,
         Timers &timers)
{
  Scoped_Timer timer(timers, "SDP_ctor");
  const auto control = read_control_json(sdp_path);
  SDPB_ASSERT(control.IsObject(), "Expected an object in control.json");
  working_basis = read_sdp_working_basis(sdp_path, control, block_info);
  initial_scale_log2 = read_initial_scale_log2(control, block_info);
  problem = read_checked_problem(control, block_info, sdp_path);
  read_objectives(sdp_path, objective_const, dual_objective_b, timers);
  // normalization will be used only at rank=0
  if(mpi::Rank() == 0)
    {
      if(problem && !problem->working_basis_hash.empty())
        {
          SDPB_ASSERT(working_basis, "Missing working basis in ", sdp_path);
          working_basis->matrix_hash = problem->working_basis_hash;
          // Fail before the solve. Every later read checks the open file too.
          (void)working_basis->open_matrix();
        }
      normalization = read_normalization(sdp_path, timers);
      if(problem)
        SDPB_ASSERT(
          problem->eliminated.has_value() == normalization.has_value()
            && (!normalization
                || *problem->eliminated == normalization->eliminated),
          "The eliminated component disagrees between control.json and "
          "normalization.json in ",
          sdp_path);
    }
  read_block_data(sdp_path, block_info, *this, timers);
  finish(block_info, timers);
}

SDP::SDP(const SDP_Source &source, const SDP_Objective &objective,
         const Block_Info &block_info, Timers &timers)
    : dual_objective_b(objective.b.size(), 1),
      objective_const(objective.constant)
{
  Scoped_Timer timer(timers, "SDP_ctor");
  for(size_t row = 0; row < objective.b.size(); ++row)
    dual_objective_b.Set(row, 0, objective.b[row]);
  // normalization will be used only at rank=0
  if(mpi::Rank() == 0 && objective.normalization.has_value())
    normalization = make_normalization(objective.normalization.value());
  read_block_data(source, block_info, *this, timers);
  finish(block_info, timers);
}

void SDP::finish(const Block_Info &block_info, Timers &timers)
{
  {
    Scoped_Timer validate_timer(timers, "validate");
    validate(block_info);
  }

  // The bases never change, and every iteration multiplies by them
  Scoped_Timer residues_timer(timers, "bases_residues");
  parallel_for(bases_blocks.size(), [&](const size_t index) {
    bilinear_bases[index].keep_residues(Residues_Of::rows);
    bilinear_bases[index].keep_residues(Residues_Of::columns);
    bases_blocks[index].keep_residues(Residues_Of::columns);
  });
}

void SDP::validate(const Block_Info &block_info) const noexcept(false)
{
  const size_t num_blocks = block_info.block_indices.size();

  const auto error_prefix = "Invalid SDP: ";

  {
    // Check array sizes
    SDPB_ASSERT_EQUAL(primal_objective_c.blocks.size(), num_blocks,
                      error_prefix);
    SDPB_ASSERT_EQUAL(free_var_matrix.blocks.size(), num_blocks, error_prefix);
    SDPB_ASSERT_EQUAL(bilinear_bases.size(), 2 * num_blocks, error_prefix);
    SDPB_ASSERT_EQUAL(bases_blocks.size(), 2 * num_blocks);
  }

  // Check dual_objective_b
  const auto &b = dual_objective_b;
  {
    SDPB_ASSERT_EQUAL(b.Width(), 1, error_prefix);
  }

  // Check normalization size.
  // NB: normalization can be missing if SDP is from XML input,
  // or if SDP is generated by SDPB 2.6.1 or earlier.
  if(normalization.has_value())
    SDPB_ASSERT_EQUAL(normalization->values.size(),
                      dual_objective_b.Height() + 1);

  for(size_t index = 0; index < num_blocks; ++index)
    {
      const auto block_index = block_info.block_indices.at(index);

      const auto error_prefix_index
        = BuildString(error_prefix, "block_index = ", block_index, ": ");

      {
        // Check vector c and matrix B
        const auto &c = primal_objective_c.blocks.at(index);
        const auto &B = free_var_matrix.blocks.at(index);

        const auto P = block_info.get_schur_block_size(block_index);
        const auto N = b.Height();

        SDPB_ASSERT_EQUAL(c.Height(), P, error_prefix_index);
        SDPB_ASSERT_EQUAL(c.Width(), 1, error_prefix_index);
        SDPB_ASSERT_EQUAL(B.Height(), P, error_prefix_index);
        SDPB_ASSERT_EQUAL(B.Width(), N, error_prefix_index);
      }

      for(const size_t parity : {0, 1})
        {
          const auto error_prefix_index_parity
            = BuildString(error_prefix_index, "parity = ", parity, ": ");

          {
            // Check bilinear_bases matrix size
            // Should be consistent with Dual_Constraint_Group::Dual_Constraint_Group()
            auto &bilinear_bases_matrix
              = bilinear_bases.at(2 * index + parity);

            const size_t height
              = block_info.get_bilinear_bases_height(block_index, parity);
            const size_t width
              = block_info.get_bilinear_bases_width(block_index, parity);

            SDPB_ASSERT_EQUAL(bilinear_bases_matrix.Height(), height,
                              error_prefix_index_parity);
            SDPB_ASSERT_EQUAL(bilinear_bases_matrix.Width(), width,
                              error_prefix_index_parity);
          }

          {
            // Check bases_block size
            const auto &bases_block = bases_blocks.at(2 * index + parity);

            const auto height
              = block_info.get_psd_matrix_block_size(block_index, parity);
            const auto width = block_info.get_bilinear_pairing_block_size(
              block_index, parity);

            SDPB_ASSERT_EQUAL(bases_block.Height(), height,
                              error_prefix_index_parity);
            SDPB_ASSERT_EQUAL(bases_block.Width(), width,
                              error_prefix_index_parity);
          }
        }
    }
}
}

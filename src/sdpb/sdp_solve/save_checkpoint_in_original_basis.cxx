#include "save_checkpoint_in_original_basis.hxx"
#include "to_original_basis.hxx"
#include "SDP_Solver/save_binary_checkpoint.hxx"
#include "sdpb/matrix/Cholesky_Factor.hxx"

namespace Sdpb
{
namespace
{
namespace fs = std::filesystem;
using Factors = SDP_Working_Basis::Encoding_Scaling_Factors;

// Change every m by m submatrix A of the symmetric block to R A R^T.
// The m columns of R are the new coordinates of the old basis.
void congruence(const Matrix &R, const Orientation op, Matrix &block)
{
  const auto m = R.Height();
  SDPB_ASSERT(m > 0 && block.Height() % m == 0);
  Matrix tmp(m, m);
  for(int64_t i = 0; i < block.Height(); i += m)
    for(int64_t j = 0; j <= i; j += m)
      {
        auto A = View(block, i, j, m, m);
        Gemm(op, Orientation::NORMAL, 1, R, A, 0, tmp);
        Gemm(Orientation::NORMAL,
             op == Orientation::NORMAL ? Orientation::TRANSPOSE
                                       : Orientation::NORMAL,
             1, tmp, R, 0, A);
      }
  MakeSymmetric(UpperOrLower::LOWER, block);
}

// For a change of sample weights by s, the original x is s x'.
// L L^T = Q' diag(1/s) Q'^T changes each polynomial basis back.
// The inverse on X and transpose on Y preserve the pairing Tr(XY).
void undo_encoding_scaling_factors(const SDP &sdp, const Block_Info &blocks,
                                   const Factors &factors, Solver_State &state)
{
  parallel_for(blocks.block_indices.size(), [&](size_t local) {
    const auto &s = factors.at(blocks.block_indices.at(local));
    if(s.empty())
      return;
    auto &x = state.x.blocks.at(local);
    for(int64_t i = 0; i < x.Height(); ++i)
      x.Set(i, 0, x.Get(i, 0) * s.at(i % s.size()));
    Matrix weights(s.size(), 1);
    for(size_t k = 0; k < s.size(); ++k)
      weights.Set(k, 0, BigFloat(1) / s.at(k));
    for(size_t b : {2 * local, 2 * local + 1})
      {
        const auto &Q = sdp.bilinear_bases.at(b);
        const auto m = Q.Height();
        if(!m)
          continue;
        Matrix gram(m, m);
        WeightedGram(1, Q, weights, 0, gram);
        const Cholesky_Factor L(gram, Cholesky_Factor::Prepare::step_length);
        Matrix inverse(m, m);
        Zero(inverse);
        ShiftDiagonal(inverse, 1);
        L.lower_triangular_solve(inverse);
        congruence(inverse, Orientation::NORMAL, state.X.blocks.at(b));
        congruence(L.get_L(), Orientation::TRANSPOSE, state.Y.blocks.at(b));
      }
  });
}
}

static void
write_binary_checkpoint_data(std::ofstream &out, const Solver_State &state)
{
  write_checkpoint_blocks(state.x.blocks, out);
  write_checkpoint_blocks(state.X.blocks, out);
  write_checkpoint_matrix(state.y, out);
  write_checkpoint_blocks(state.Y.blocks, out);
}

void save_checkpoint_in_original_basis(
  const fs::path &checkpoint, const Solver_State &state, const SDP &sdp,
  const Block_Info &block_info,
  const std::optional<Original_Functional> &original, Verbosity verbosity,
  const boost::property_tree::ptree &parameters)
{
  const auto original_basis_dir = checkpoint / "home";
  const auto temporary = checkpoint / "home.new";
  std::optional<Solver_State> original_state;
  std::vector<uint8_t> bytes;
  rethrow_on_all_processes("Changing the state to the original basis", [&] {
    original_state = state;
    undo_encoding_scaling_factors(
      sdp, block_info,
      sdp.working_basis.value().encoding_scaling_factors.value(),
      *original_state);
    auto &y = original_state->y;
    bytes.resize(checkpoint_elements_size(y));
    if(mpi::Rank() == 0)
      {
        const auto &[values, normalization, precision] = original.value();
        if(auto &problem = original_state->problem; problem.has_value())
          {
            if(sdp.working_basis->normalization_omitted)
              problem->eliminated.reset();
            else
              problem->eliminated = normalization.eliminated;
            problem->working_basis_hash.clear();
            for(auto &block : problem->blocks)
              block.start_measure_hash.clear();
          }
        SDPB_ASSERT_EQUAL(values.size(), size_t(y.Height()));
        for(int64_t i = 0; i < y.Height(); ++i)
          y.Set(i, 0, BigFloat(values.at(i), 10, checkpoint_precision()));
        write_checkpoint_elements(y, bytes.data());
      }
  });
  mpi::Broadcast(bytes.data(), bytes.size(), 0);
  rethrow_on_all_processes("Sharing the original functional", [&] {
    if(mpi::Rank() != 0)
      set_checkpoint_elements(bytes, original_state->y,
                              checkpoint_precision());
  });
  const auto generation = read_checkpoint_metadata(checkpoint).current.value();
  rethrow_on_all_processes(
    "Publishing the checkpoint in the original basis", [&] {
      if(mpi::Rank() == 0)
        {
          SDPB_ASSERT(
            !exists(symlink_status(original_basis_dir)),
            "Refusing to replace ", original_basis_dir,
            ". For an older export, convert again with the same "
            "working basis, start from its parent working checkpoint "
            "and write to a new checkpoint directory.");
          SDPB_ASSERT(create_directory(temporary), "Move aside ", temporary);
        }
    });
  std::deque<fs::path> written;
  save_binary_checkpoint(temporary, block_info.block_indices, verbosity,
                         parameters, original_state->problem, *original_state,
                         written, generation);
  rethrow_on_all_processes("Publishing the checkpoint in the original basis",
                           [&] {
                             if(mpi::Rank() == 0)
                               fs::rename(temporary, original_basis_dir);
                           });
}
}

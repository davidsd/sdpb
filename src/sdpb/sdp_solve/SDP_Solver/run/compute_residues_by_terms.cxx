#include "compute_residues_and_errors.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

namespace Sdpb
{
void subtract_traces_by_terms(const Block_Info &block_info,
                              const std::vector<Matrix> &bilinear_bases,
                              const Paired_Block_Diagonal_Matrix &Y,
                              Block_Vector &residues)
{
  // Different pairs write disjoint subvectors. Both parities contribute
  // to the same entry, once each, also for an off-diagonal pair.
  parallel_for(block_info.block_indices.size(), [&](const size_t index) {
    const size_t block = block_info.block_indices.at(index);
    parallel_for_each_pair(
      block_info.dimensions.at(block),
      [&](const size_t row, const size_t column) {
        auto d = get_subvector(residues.blocks.at(index), row, column,
                               block_info.num_points.at(block));
        for(const size_t parity : {0, 1})
          {
            const auto &basis = bilinear_bases.at(2 * index + parity);
            const auto Y_block = get_submatrix(Y.get_block(index, parity), row,
                                               column, basis.Height());
            SubtractQuadraticForms(basis, Y_block, d);
          }
      });
  });
}

void compute_dual_residues_by_terms(const Block_Info &block_info,
                                    const SDP &sdp, const Matrix &y,
                                    const Paired_Block_Diagonal_Matrix &Y,
                                    Block_Vector &dual_residues)
{
  dual_residues = sdp.primal_objective_c;
  subtract_traces_by_terms(block_info, sdp.bilinear_bases, Y, dual_residues);
  parallel_for(block_info.block_indices.size(), [&](const size_t index) {
    Gemv(Orientation::NORMAL, -1, sdp.free_var_matrix.blocks.at(index), y, 1,
         dual_residues.blocks.at(index));
  });
}

void compute_residues_and_errors_by_terms(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &x,
  const Paired_Block_Diagonal_Matrix &X, const Matrix &y,
  const Paired_Block_Diagonal_Matrix &Y,
  Paired_Block_Diagonal_Matrix &primal_residues, BigFloat &primal_error_P,
  Block_Vector &dual_residues, BigFloat &dual_error, Timers &timers)
{
  Scoped_Timer residues_timer(timers, "computeResiduesByTerms");
  compute_primal_residues_by_terms(block_info, sdp.bilinear_bases, x, X,
                                   primal_residues);
  primal_error_P = primal_residues.max_abs();
  compute_dual_residues_by_terms(block_info, sdp, y, Y, dual_residues);
  dual_error = dual_residues.max_abs();
}
}

#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdp_solve/Block_Info.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "fixed_width.hxx"

void compute_A_X_inv(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &X_cholesky,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_X_inv);

void compute_A_Y(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &Y,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_Y);

void compute_bilinear_pairings(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &X_cholesky,
  const Paired_Block_Diagonal_Matrix &Y,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_X_inv,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_Y,
  const int fixed_width_limbs, Timers &timers)
{
  Scoped_Timer congruence_timer(timers, "bilinear_pairings");
  if(fixed_width_limbs > 0)
    {
      // fixed_width_bilinear: the same pairings on fixed-width floats
      std::vector<size_t> block_sizes, dims;
      for(size_t Q_index = 0; Q_index < bases_blocks.size() / 2; ++Q_index)
        {
          const size_t block_index = block_info.block_indices.at(Q_index);
          block_sizes.push_back(block_info.num_points.at(block_index));
          dims.push_back(block_info.dimensions.at(block_index));
        }
      Fixed_Width_Bilinear::compute(block_sizes, dims, X_cholesky.blocks,
                                    Y.blocks, bases_blocks, fixed_width_limbs,
                                    A_X_inv, A_Y, &timers);
      return;
    }
  compute_A_X_inv(block_info, X_cholesky, bases_blocks, A_X_inv);

  compute_A_Y(block_info, Y, bases_blocks, A_Y);
}

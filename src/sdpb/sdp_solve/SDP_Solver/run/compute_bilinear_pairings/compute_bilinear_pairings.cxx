#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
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
  Timers &timers)
{
  Scoped_Timer congruence_timer(timers, "bilinear_pairings");
  compute_A_X_inv(block_info, X_cholesky, bases_blocks, A_X_inv);

  compute_A_Y(block_info, Y, bases_blocks, A_Y);
}
}

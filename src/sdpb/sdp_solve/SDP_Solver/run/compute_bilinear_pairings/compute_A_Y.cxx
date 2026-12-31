#include "compute_bilinear_pairings.hxx"

namespace Sdpb
{
// A_Y = bilinear_base^T Y bilinear_base for each block

void compute_A_Y(const Paired_Block_Diagonal_Matrix &Y,
                 const std::vector<Matrix> &bases_blocks,
                 Paired_Block_Diagonal_Matrix &A_Y)
{
  SDPB_ASSERT_EQUAL(Y.blocks.size(), bases_blocks.size());
  SDPB_ASSERT_EQUAL(A_Y.blocks.size(), bases_blocks.size());
  parallel_for(bases_blocks.size(), [&](const size_t index) {
    const auto &block = bases_blocks[index];
    // Y and the bases both have their residues for this order
    Matrix QT_Y(block.Width(), block.Height());
    Gemm(Orientation::TRANSPOSE, Orientation::NORMAL, BigFloat(1), block,
         Y.blocks[index], BigFloat(0), QT_Y);
    Trrk(UpperOrLower::LOWER, Orientation::NORMAL, Orientation::NORMAL,
         BigFloat(1), QT_Y, block, BigFloat(0), A_Y.blocks[index]);
    MakeSymmetric(UpperOrLower::LOWER, A_Y.blocks[index]);
  });
}
}

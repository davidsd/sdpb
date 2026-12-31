#include "Block_Diagonal_Matrix.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"

namespace Sdpb
{
Block_Diagonal_Matrix::Block_Diagonal_Matrix(
  const std::vector<size_t> &block_sizes,
  const std::vector<size_t> &block_indices)
{
  blocks.reserve(block_indices.size());
  for(auto &block_index : block_indices)
    {
      Abstract_Block_Diagonal_Matrix::add_block(block_sizes.at(block_index));
    }
}

Paired_Block_Diagonal_Matrix::Paired_Block_Diagonal_Matrix(
  const std::vector<size_t> &block_sizes,
  const std::vector<size_t> &block_indices)
{
  blocks.reserve(block_indices.size() * 2);
  for(auto &block_index : block_indices)
    {
      Abstract_Block_Diagonal_Matrix::add_block(
        block_sizes.at(block_index * 2));
      Abstract_Block_Diagonal_Matrix::add_block(
        block_sizes.at(block_index * 2 + 1));
    }
}
Matrix &Paired_Block_Diagonal_Matrix::get_block(const size_t block_index,
                                                const size_t parity)
{
  SDPB_ASSERT(parity == 0 || parity == 1, SDPB_DEBUG_STRING(parity));
  return blocks.at(2 * block_index + parity);
}
const Matrix &
Paired_Block_Diagonal_Matrix::get_block(const size_t block_index,
                                        const size_t parity) const
{
  SDPB_ASSERT(parity == 0 || parity == 1, SDPB_DEBUG_STRING(parity));
  return blocks.at(2 * block_index + parity);
}

namespace
{
// block_name(index) describes A.blocks[index] in the error message
template <class Block_Name>
void cholesky_decomposition(const std::vector<Matrix> &A,
                            const Cholesky_Factor::Prepare prepare,
                            Block_Diagonal_Cholesky &L,
                            const std::string &name,
                            const Precision_Failure_Reason reason,
                            const std::vector<size_t> &block_indices,
                            const Block_Name &block_name)
{
  L.blocks.resize(A.size());
  parallel_for(A.size(), [&](const size_t index) {
    // FIXME: Use pivoting?
    try
      {
        L.blocks[index] = Cholesky_Factor(A[index], prepare);
      }
    catch(const Not_Positive_Definite &e)
      {
        const size_t block
          = A.size() == block_indices.size() ? index : index / 2;
        throw Higher_Precision_Needed(
          reason, block_indices.at(block),
          BuildString(name, ", ", block_name(index), ": ", e.what()));
      }
    catch(std::exception &e)
      {
        SDPB_RUNTIME_ERROR("Error when computing Cholesky decomposition of ",
                           name, ", ", block_name(index), ": ", e.what());
      }
  });
}
}

void cholesky_decomposition(const Block_Diagonal_Matrix &A,
                            const Cholesky_Factor::Prepare prepare,
                            Block_Diagonal_Cholesky &L,
                            const std::vector<size_t> &block_indices,
                            const std::string &name,
                            const Precision_Failure_Reason reason)
{
  SDPB_ASSERT_EQUAL(A.blocks.size(), block_indices.size(), name);
  cholesky_decomposition(A.blocks, prepare, L, name, reason, block_indices,
                         [&](const size_t index) {
                           return BuildString("block_index = ",
                                              block_indices[index]);
                         });
}

void cholesky_decomposition(const Paired_Block_Diagonal_Matrix &A,
                            const Cholesky_Factor::Prepare prepare,
                            Block_Diagonal_Cholesky &L,
                            const std::vector<size_t> &block_indices,
                            const std::string &name,
                            const Precision_Failure_Reason reason)
{
  SDPB_ASSERT_EQUAL(A.blocks.size(), 2 * block_indices.size(), name);
  cholesky_decomposition(A.blocks, prepare, L, name, reason, block_indices,
                         [&](const size_t index) {
                           return BuildString(
                             "block_index = ", block_indices[index / 2],
                             ", parity = ", index % 2);
                         });
}
}

#include "initialize_schur_complement_solver.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

namespace Sdpb
{
// Compute the SchurComplement matrix using A_X_inv and
// A_Y and the formula
//
//   S_{(j,r1,s1,k1), (j,r2,s2,k2)} = \sum_{b \in blocks[j]}
//          (1/4) (A_X_inv_{ej s1 + k1, ej r2 + k2}*
//                 A_Y_{ej s2 + k2, ej r1 + k1} +
//                 swaps (r1 <-> s1) and (r2 <-> s2))
//
// where ej = d_j + 1.

void compute_schur_complement(const Block_Info &block_info,
                              const Paired_Block_Diagonal_Matrix &A_X_inv,
                              const Paired_Block_Diagonal_Matrix &A_Y,
                              Block_Diagonal_Matrix &schur_complement,
                              Timers &timers)
{
  Scoped_Timer schur_complement_timer(timers, "schur_complement");

  parallel_for(block_info.block_indices.size(), [&](const size_t index) {
    const size_t block_index(block_info.block_indices[index]),
      block_size(block_info.num_points[block_index]),
      dim(block_info.dimensions[block_index]);
    auto &schur_complement_block = schur_complement.blocks[index];

    // Rows (r1,s1) and columns (r2,s2) of S.
    // S is symmetric, so compute only the pairs of its lower triangle.
    parallel_for_each_pair(dim, [&](const size_t r1, const size_t s1) {
      parallel_for_each_pair(s1 + 1, [&](const size_t r2, const size_t s2) {
        if(pair_index(r2, s2) > pair_index(r1, s1))
          return;

        // The four terms of the formula for each parity. A swap of equal
        // indices gives the same term again: take it once with twice the
        // weight.
        std::vector<Hadamard_Product> factors;
        for(const size_t parity : {0, 1})
          {
            const auto &X_inv_block = A_X_inv.get_block(index, parity);
            const auto &Y_block = A_Y.get_block(index, parity);
            const auto add_term
              = [&](const size_t row_1, const size_t column_1,
                    const size_t row_2, const size_t column_2) {
                  // A_Y is symmetric
                  factors.push_back(
                    {get_submatrix(X_inv_block, column_1, row_2, block_size),
                     get_submatrix(Y_block, row_1, column_2, block_size)});
                };
            add_term(r1, s1, r2, s2);
            if(r1 != s1)
              add_term(s1, r1, r2, s2);
            if(r2 != s2)
              add_term(r1, s1, s2, r2);
            if(r1 != s1 && r2 != s2)
              add_term(s1, r1, s2, r2);
          }
        const BigFloat weight = BigFloat(2) / factors.size();
        SumOfHadamardProducts(weight, factors,
                              get_submatrix(schur_complement_block,
                                            pair_index(r1, s1),
                                            pair_index(r2, s2), block_size));
      });
    });
    MakeSymmetric(UpperOrLower::LOWER, schur_complement_block);
  });
}
}

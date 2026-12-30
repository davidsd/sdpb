// A triangular solve by products in forward order. A diagonal piece is
// stored inverted; a piece below it is used for an update. The pieces
// are prepared once for all panels of right-hand sides.
#pragma once

#include "sdpb/matrix/kernels/residue_product.hxx"

#include <vector>

namespace Sdpb::kernels
{
struct Triangular_Product
{
  size_t source, target; // first row of the solved and updated parts
  Residue_Matrix matrix;
};

using Triangular_Solve = std::vector<Triangular_Product>;

// Solve T X = B (B on the right) or X T^t = B (B on the left), in place.
template <int L>
void apply_inverse(const Triangular_Solve &products, const Residues_Of vectors,
                   const Array_View<Fixed_Float<L>> &B, const Tile_Size tile)
{
  const bool transposed = vectors == Residues_Of::rows;
  for(const auto &product : products)
    {
      const auto &left = product.matrix;
      const auto source = transposed
                            ? B.block(0, product.source, B.height, left.inner)
                            : B.block(product.source, 0, left.inner, B.width);
      const Residue_Matrix right(vectors, Residue_Matrix::Bits{left.num_bits},
                                 Array_View<const Fixed_Float<L>>(source));
      const auto entry = [&](size_t i, size_t j) -> Fixed_Float<L> & {
        return transposed ? B(j, product.target + i)
                          : B(product.target + i, j);
      };
      if(product.source == product.target)
        residue_product<L>(
          left, right,
          [&](size_t i, size_t j, const Fixed_Float<L> &sum) {
            entry(i, j) = sum;
          },
          Entries::all, tile);
      else
        residue_product<L + 1>(
          left, right,
          [&](size_t i, size_t j, const Fixed_Float<L + 1> &sum) {
            auto &a = entry(i, j);
            a = convert<L>(convert<L + 1>(a) - sum);
          },
          Entries::all, tile);
    }
}
}

#pragma once

#include "Working_Basis.hxx"
#include "component_classes.hxx"
#include "../Dual_Constraint_Group.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include "sdpb/matrix/Cholesky_Factor.hxx"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <vector>

namespace Sdpb
{
// The working basis of a polynomial matrix program: a basis T of the
// functional (Working_Basis.hxx) in which the matrix Q of SDPB's first
// iteration is close to 1.
//
// Let P_rs be the samples of the program's polynomials for the pair (r, s) of
// a block, a column for each component of the functional, V the block's
// bilinear bases, and 2^e the scale of its start
// (compute_initial_scale_log2.hxx). Before the normalization is imposed, Q is
// there the Gram matrix
//
//   G = sum_blocks 2^(2 e) sum_(r <= s) w_rs P_rs^T H^-1 P_rs,
//   H_kl = sum_parity (V^T V)_kl^2,   w_rs = 1 for r = s and 2 for r < s.
//
// T is made such that T^T G T = 1, and that the program keeps its zeros: the
// components are divided into classes by the places where they are not zero
// (component_classes.hxx), and each class X is made orthonormal against the
// classes L below it. With G = U^T U the Cholesky decomposition of G on the
// components (L, X), the columns of T for X are the last |X| columns of U^-1.
//
// The working basis is made before the normalization is imposed, because that
// adds a multiple of one column to all others, and so couples every class.
//
// Blocks of degree 0 are left out: components of otherwise unrelated classes
// meet there, and are not made orthogonal. Their scale is chosen after the
// change of basis (scale_degree_0_blocks.hxx).

struct Working_Basis_Report
{
  // Classes of components (component_classes.hxx), and the number of
  // components in the largest one
  size_t num_classes = 0;
  size_t largest_class = 0;
  size_t num_entries = 0;
  size_t num_degree_0_blocks = 0;
  // Decimal digits that are expected to cancel in a column of the SDP,
  // log10 sum_i |T_ij| sqrt(G_ii): the largest, and the median
  double expected_digits_lost = 0;
  double median_digits_lost = 0;
  double seconds_gram = 0;
  // Factorization includes the inverse triangular factor.
  double seconds_basis = 0;
  double seconds_cholesky = 0;
};

// Use at the precision that G is to have.
class Working_Basis_Maker
{
public:
  explicit Working_Basis_Maker(size_t num_components);

  // Takes what is needed from a block of this rank, which can then be freed.
  // The group must have been made without a normalization.
  void add(const Dual_Constraint_Group &group);

  // Makes the working basis, and writes it to output_file on rank 0. Uses up
  // what add() has taken. Collective. initial_scale_log2: e for each block of
  // the program, on every rank; empty for e = 0
  Working_Basis_Report
  make(const std::filesystem::path &output_file,
       const std::vector<int64_t> &initial_scale_log2, Verbosity verbosity);

private:
  // A term of the Gram matrix
  struct Pair
  {
    size_t block_index = 0;
    bool is_diagonal = false;
    // The components that are not zero, and their columns of P_rs
    std::vector<size_t> components;
    Matrix P;
    // H = L L^T, shared by the pairs of the block
    std::shared_ptr<const Cholesky_Factor> factor;
  };
  size_t num_components;
  std::vector<Pair> pairs;
  // For each component, the entries of this rank's blocks where it is not zero
  std::vector<std::vector<Block_Entry>> entries;
  size_t num_degree_0_blocks = 0;
  double seconds_add = 0;

  std::vector<Matrix>
  make_gram(const std::vector<std::vector<size_t>> &blocks,
            const std::vector<int64_t> &initial_scale_log2);
  [[nodiscard]] std::vector<std::vector<Block_Entry>> all_entries() const;
};
}

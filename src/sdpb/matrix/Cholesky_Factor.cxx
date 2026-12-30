#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"

#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/factor_and_invert.hxx"
#include "sdpb/matrix/kernels/sparse_traces.hxx"
#include "sdpb/matrix/kernels/step_limiting_eigenvalue.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <optional>
#include <vector>

namespace Sdpb
{
using kernels::Array_View;
using kernels::Fixed_Float;
using kernels::Matrix_Access;
using kernels::Residue_Matrix;

namespace
{
// B := D^-1 B, D the powers of two 2^exponents[i]. With A = D A' D and L = D
// L', L^-1 = L'^-1 D^-1 and A^-1 = D^-1 A'^-1 D^-1
template <int W>
void scale_rows(Matrix &B, const std::vector<int32_t> &exponents)
{
  const auto b = Matrix_Access::write<W>(B);
  for(size_t j = 0; j < b.width; ++j)
    for(size_t i = 0; i < b.height; ++i)
      b(i, j) = ldexp(b(i, j), -exponents.at(i));
}
template <int W> void multiply_from_left(const Residue_Matrix &left, Matrix &B)
{
  // Hold a reference to the residues of B through the overwrite.
  const auto right = Matrix_Access::residues<W>(B, Residues_Of::columns,
                                                left.basis().num_digits);
  const auto b = Matrix_Access::write<W>(B);
  kernels::residue_product<W>(
    left, *right,
    [&](size_t i, size_t j, const Fixed_Float<W> &value) { b(i, j) = value; });
}

// A' = L' L'^T with K words, where A = D A' D for powers of two D
template <int K, int W>
kernels::Scaled_Factor<K>
factor_block(const Array_View<const Fixed_Float<W>> &A)
{
  auto result = kernels::scale_factor_and_invert<K>(A);
  if(!result)
    throw Not_Positive_Definite(
      BuildString("Nonpositive pivot in a block of order ", A.height, " at ",
                  K, " words"));
  return std::move(*result);
}
}

// To multiply by L^-1 and A^-1: L = D L' and A = D A' D
struct Cholesky_Factor::Solves
{
  Residue_Matrix L_inverse, A_inverse; // of L'^-1 and A'^-1
  std::vector<int32_t> row_exponents;  // log2 of D
  std::vector<int32_t> log2_sqrt_inverse_diagonal; // log2 of sqrt((A^-1)_ii)
};

Cholesky_Factor::Cholesky_Factor() = default;
Cholesky_Factor::~Cholesky_Factor() = default;
Cholesky_Factor::Cholesky_Factor(Cholesky_Factor &&) noexcept = default;
Cholesky_Factor &Cholesky_Factor::operator=(Cholesky_Factor &&) noexcept
  = default;

Cholesky_Factor::Cholesky_Factor(const Matrix &A, const Prepare prepare)
    : L(A.Height(), A.Width()), L_inverse(A.Height(), A.Width())
{
  SDPB_ASSERT_EQUAL(A.Height(), A.Width());
  with_words(A.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    const auto a = Matrix_Access::read<W>(A);
    const auto store = [&](const auto &scaled) {
      scaled.get_factor(Matrix_Access::write<W>(L));
      scaled.get_inverse(Matrix_Access::write<W>(L_inverse));
    };
    switch(prepare)
      {
      case Prepare::step_length: return store(factor_block<W>(a));
        case Prepare::solves_and_step_length: {
          // The extra word follows L^-1 through the product A^-1 = L^-T L^-1.
          constexpr int K = W + 1;
          constexpr int digits = kernels::digits_with_guard_word<W>;
          const auto scaled = factor_block<K>(a);
          store(scaled);
          kernels::Array<Fixed_Float<K>> product(a.height, a.height);
          kernels::gram_matrix<K>(scaled.inverse.view(), product.view());
          const auto residues = [&](const kernels::Array<Fixed_Float<K>> &M) {
            return Residue_Matrix(Residues_Of::rows, digits,
                                  Array_View<const Fixed_Float<K>>(M.view()));
          };
          std::vector<int32_t> log2_sqrt_inverse_diagonal(a.height);
          for(size_t i = 0; i < a.height; ++i)
            log2_sqrt_inverse_diagonal[i]
              = kernels::half_rounded_up(product(i, i).exponent)
                - scaled.row_exponents[i];
          solves = std::make_unique<Solves>(
            Solves{residues(scaled.inverse), residues(product),
                   scaled.row_exponents, log2_sqrt_inverse_diagonal});
          return;
        }
      }
    SDPB_LOGIC_ERROR("Unknown Cholesky operation");
  });
}

void Cholesky_Factor::lower_triangular_solve(Matrix &B) const
{
  SDPB_ASSERT_EQUAL(B.Height(), L.Height());
  if(B.Width() == 1)
    return Sdpb::lower_triangular_solve(L, B);
  with_words(B.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    if(!solves)
      return kernels::solve_lower<W>(Matrix_Access::read<W>(L),
                                     Matrix_Access::write<W>(B));
    scale_rows<W>(B, solves->row_exponents);
    multiply_from_left<W>(solves->L_inverse, B);
  });
}

void Cholesky_Factor::cholesky_solve(Matrix &B) const
{
  SDPB_ASSERT_EQUAL(B.Height(), L.Height());
  SDPB_ASSERT(solves, "cholesky_solve needs Prepare::solves_and_step_length");
  with_words(B.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    scale_rows<W>(B, solves->row_exponents);
    multiply_from_left<W>(solves->A_inverse, B);
    scale_rows<W>(B, solves->row_exponents);
  });
}

std::vector<size_t>
sparsest_first(const std::vector<std::vector<Sparse_Entry>> &matrices)
{
  std::vector<size_t> result;
  for(size_t p = 0; p < matrices.size(); ++p)
    if(!matrices.at(p).empty())
      result.push_back(p);
  std::stable_sort(result.begin(), result.end(), [&](size_t p, size_t q) {
    return matrices.at(p).size() < matrices.at(q).size();
  });
  return result;
}

int64_t Cholesky_Factor::add_traces_and_estimate_lost_bits(
  const std::vector<std::vector<Sparse_Entry>> &F, const Matrix &B,
  Matrix_View S, const Work_Share share,
  const std::optional<int64_t> bits) const
{
  SDPB_ASSERT(share.index < share.count, SDPB_DEBUG_STRING(share.index),
              SDPB_DEBUG_STRING(share.count));
  SDPB_ASSERT_EQUAL(B.Height(), L.Height());
  SDPB_ASSERT_EQUAL(B.Width(), L.Height());
  SDPB_ASSERT(S.Width() <= S.Height() && size_t(S.Height()) <= F.size(),
              SDPB_DEBUG_STRING(S.Width()), SDPB_DEBUG_STRING(S.Height()),
              SDPB_DEBUG_STRING(F.size()));
  SDPB_ASSERT(
    solves,
    "add_traces_and_estimate_lost_bits needs Prepare::solves_and_step_length");
  // Within this range symmetry lets us sum over the sparser matrix.
  // Put all earlier columns first, so they contribute only as F_p and
  // we never have to form A^-1 F_q B again for an earlier column.
  auto order = sparsest_first(F);
  const size_t first = S.Height() - S.Width();
  if(size_t(S.Height()) < F.size())
    order.erase(
      std::remove_if(order.begin(), order.end(),
                     [&](size_t p) { return p >= size_t(S.Height()); }),
      order.end());
  if(first)
    std::stable_partition(order.begin(), order.end(),
                          [&](size_t p) { return p < first; });
  if(order.empty() || order.back() < first)
    return 0;
  // Size the residue array for the whole block in every range. Then
  // the pool reuses one allocation instead of keeping each prefix.
  size_t capacity = 0;
  for(const auto &matrix : F)
    capacity += matrix.size();
  std::vector<const std::vector<Sparse_Entry> *> sorted;
  for(const auto p : order)
    sorted.push_back(&F.at(p));

  return with_words(B.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    const auto &diagonal = solves->log2_sqrt_inverse_diagonal;
    const auto add
      = [&](const Residue_Matrix &matrix, const std::vector<int32_t> &scales) {
          return kernels::add_sparse_traces<W>(
            sorted, order, capacity, {matrix, scales, diagonal},
            Matrix_Access::read<W>(B), Matrix_Access::write<W>(S), share);
        };

    if(bits && *bits < solves->A_inverse.num_bits)
      {
        SDPB_ASSERT(*bits > 0, SDPB_DEBUG_STRING(*bits));
        // The solves that form dY still need the full inverse. Form just
        // this block again from L^-1, scaled by the diagonal of A^-1 on
        // both sides so its entries are at most one before truncation.
        const auto inverse = Matrix_Access::read<W>(L_inverse);
        kernels::Array<Fixed_Float<W>> product(inverse.height, inverse.width);
        kernels::gram_matrix<W>(inverse, product.view());
        for(size_t j = 0; j < inverse.width; ++j)
          for(size_t i = 0; i < inverse.height; ++i)
            product(i, j) = ldexp(product(i, j), -diagonal[i] - diagonal[j]);
        const int num_bits = std::max(kernels::digit_bits, int(*bits));
        return add(
          Residue_Matrix(Residues_Of::rows, Residue_Matrix::Bits{num_bits},
                         Array_View<const Fixed_Float<W>>(product.view())),
          diagonal);
      }

    std::vector<int32_t> scales;
    for(const auto exponent : solves->row_exponents)
      scales.push_back(-exponent);
    return add(solves->A_inverse, scales);
  });
}

std::optional<BigFloat>
Cholesky_Factor::step_limiting_eigenvalue(const Matrix &M, const Matrix &dM,
                                          const BigFloat &gamma) const
{
  SDPB_ASSERT_EQUAL(M.Height(), L.Height());
  SDPB_ASSERT_EQUAL(M.Width(), L.Height());
  SDPB_ASSERT_EQUAL(dM.Height(), L.Height());
  SDPB_ASSERT_EQUAL(dM.Width(), L.Height());
  SDPB_ASSERT(gamma > BigFloat(0));
  return with_words(M.num_words(), [&](auto words) -> std::optional<BigFloat> {
    constexpr int W = decltype(words)::value;
    const auto eigenvalue = kernels::step_limiting_eigenvalue<W>(
      Matrix_Access::read<W>(L_inverse), Matrix_Access::read<W>(M),
      Matrix_Access::read<W>(dM), kernels::from_BigFloat<W>(gamma));
    if(!eigenvalue)
      return std::nullopt;
    return kernels::to_BigFloat(*eigenvalue);
  });
}

size_t get_heap_allocated_bytes(const Cholesky_Factor &factor)
{
  size_t bytes = get_heap_allocated_bytes(factor.L)
                 + get_heap_allocated_bytes(factor.L_inverse);
  if(factor.solves)
    bytes += sizeof(*factor.solves)
             + kernels::allocated_bytes(factor.solves->L_inverse)
             + kernels::allocated_bytes(factor.solves->A_inverse)
             + (factor.solves->row_exponents.capacity()
                + factor.solves->log2_sqrt_inverse_diagonal.capacity())
                 * sizeof(int32_t);
  return bytes;
}
}

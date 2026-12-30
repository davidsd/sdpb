#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"

#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/factor_and_invert.hxx"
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
          solves = std::make_unique<Solves>(Solves{residues(scaled.inverse),
                                                   residues(product),
                                                   scaled.row_exponents});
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
             + factor.solves->row_exponents.capacity() * sizeof(int32_t);
  return bytes;
}
}

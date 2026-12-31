#include "sdpb/matrix/Matrix.hxx"

#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/dense.hxx"
#include "sdpb/matrix/kernels/dense_dot.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <climits>
#include <optional>

namespace Sdpb
{
using kernels::Accumulator;
using kernels::Fixed_Float;
using kernels::from_BigFloat;
using kernels::Matrix_Access;
using kernels::Residue_Matrix;
using kernels::to_BigFloat;

Matrix::Storage::Storage(const int64_t height, const int64_t width)
    : height(height),
      width(width),
      words(words_for_precision(gmp::Precision()))
{
  // The dot kernels count a single dimension in int, entries in size_t.
  SDPB_ASSERT(height >= 0 && height <= INT_MAX && width >= 0
                && width <= INT_MAX,
              SDPB_DEBUG_STRING(height), SDPB_DEBUG_STRING(width));
  with_words(words, [&](auto count) {
    entries.emplace<kernels::Array<Fixed_Float<decltype(count)::value>>>(
      height, width);
  });
}

Matrix::Matrix() : Matrix(0, 0) {}
Matrix::Matrix(int64_t height, int64_t width)
    : storage(std::make_unique<Storage>(height, width))
{}
Matrix::~Matrix() = default;
Matrix::Matrix(Matrix &&) noexcept = default;
Matrix &Matrix::operator=(Matrix &&) noexcept = default;
Matrix::Matrix(const Matrix &other) : Matrix(other.Height(), other.Width())
{
  Copy(other, *this);
}
Matrix &Matrix::operator=(const Matrix &other)
{
  if(this != &other)
    {
      if(storage && Height() == other.Height() && Width() == other.Width())
        Copy(other, *this);
      else
        *this = Matrix(other);
    }
  return *this;
}

int64_t Matrix::Height() const
{
  return storage->height;
}
int64_t Matrix::Width() const
{
  return storage->width;
}
int Matrix::num_words() const
{
  return storage->words;
}
size_t Matrix::AllocatedMemory() const
{
  return size_t(Height()) * Width();
}
size_t get_heap_allocated_bytes(const Matrix &A)
{
  size_t bytes
    = sizeof(Matrix::Storage)
      + A.AllocatedMemory() * (A.num_words() + 1) * sizeof(uint64_t);
  for(const auto &cached : A.storage->residues)
    if(cached)
      bytes += sizeof(Residue_Matrix) + kernels::allocated_bytes(*cached);
  return bytes;
}

void Matrix::keep_residues(const Residues_Of vectors)
{
  with_words(num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    storage->residues.at(Matrix_Access::index(vectors))
      = Matrix_Access::residues<L>(*this, vectors,
                                   kernels::digits_with_guard_word<L>);
    storage->prepared = true;
  });
}

Const_Matrix_View::Const_Matrix_View(const Matrix &A)
    : owner(A.storage.get()), height(A.Height()), width(A.Width())
{}
Const_Matrix_View::Const_Matrix_View(const Matrix_View &A)
    : Const_Matrix_View(A.rectangle)
{}
Matrix_View::Matrix_View(Matrix &A) : owner(A.storage.get()), rectangle(A) {}
int Const_Matrix_View::num_words() const
{
  return owner->words;
}
int Matrix_View::num_words() const
{
  return owner->words;
}

Const_Matrix_View LockedView(Const_Matrix_View A, int64_t row, int64_t column,
                             int64_t height, int64_t width)
{
  SDPB_ASSERT(row >= 0 && column >= 0 && height >= 0 && width >= 0
                && height <= A.height - row && width <= A.width - column,
              SDPB_DEBUG_STRING(row), SDPB_DEBUG_STRING(column),
              SDPB_DEBUG_STRING(height), SDPB_DEBUG_STRING(width),
              SDPB_DEBUG_STRING(A.height), SDPB_DEBUG_STRING(A.width));
  A.row += row;
  A.column += column;
  A.height = height;
  A.width = width;
  return A;
}
Matrix_View
View(Matrix_View A, int64_t row, int64_t column, int64_t height, int64_t width)
{
  A.rectangle = LockedView(A.rectangle, row, column, height, width);
  return A;
}

BigFloat Const_Matrix_View::Get(int64_t i, int64_t j) const
{
  const auto entry = LockedView(*this, i, j, 1, 1);
  return with_words(num_words(), [&](auto words) {
    return to_BigFloat(
      Matrix_Access::read<decltype(words)::value>(entry)(0, 0));
  });
}
BigFloat Matrix_View::Get(int64_t i, int64_t j) const
{
  return rectangle.Get(i, j);
}
BigFloat Matrix::Get(int64_t i, int64_t j) const
{
  return Const_Matrix_View(*this).Get(i, j);
}
void Matrix::Get(int64_t i, int64_t j, BigFloat &value) const
{
  const auto entry = LockedView(*this, i, j, 1, 1);
  with_words(num_words(), [&](auto words) {
    const auto x = Matrix_Access::read<decltype(words)::value>(entry);
    kernels::set_mpf(value.gmp_float.get_mpf_t(), x(0, 0));
  });
}
void Matrix_View::Set(int64_t i, int64_t j, const BigFloat &value)
{
  auto entry = View(*this, i, j, 1, 1);
  with_words(num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    Matrix_Access::write<L>(entry)(0, 0) = from_BigFloat<L>(value);
  });
}
void Matrix::Set(int64_t i, int64_t j, const BigFloat &value)
{
  Matrix_View(*this).Set(i, j, value);
}

namespace
{
void check_same_size(Const_Matrix_View A, Const_Matrix_View B)
{
  SDPB_ASSERT_EQUAL(A.Height(), B.Height());
  SDPB_ASSERT_EQUAL(A.Width(), B.Width());
  SDPB_ASSERT_EQUAL(A.num_words(), B.num_words());
}

// body(j) for the columns j = 0 .. width - 1 of a matrix, on several threads
// if there is much work: the largest block of a problem must not keep one
// thread busy while the others wait. work_per_column: how many entries body(j)
// reads, often the height
template <class Body>
void for_each_column(const size_t work_per_column, const size_t width,
                     const Body &body)
{
  constexpr size_t entries_per_task = 4096; // some 20 microseconds
  const size_t columns_per_task = std::max<size_t>(
    1, entries_per_task / std::max<size_t>(1, work_per_column));
  kernels::parallel_for_chunks(width, columns_per_task,
                               [&](const size_t first, const size_t count) {
                                 for(size_t j = first; j < first + count; ++j)
                                   body(j);
                               });
}

// a := f(a, b) for all pairs of entries
template <class Function>
void for_each_entry(Matrix_View A, Const_Matrix_View B, const Function &f)
{
  SDPB_ASSERT(Matrix_Access::entrywise_safe(A, B),
              "Overlapping input and output views");
  check_same_size(A, B);
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::write<L>(A);
    const auto b = Matrix_Access::read<L>(B);
    for_each_column(a.height, a.width, [&](const size_t j) {
      for(size_t i = 0; i < a.height; ++i)
        a(i, j) = f(a(i, j), b(i, j));
    });
  });
}
}
Matrix &Matrix::operator+=(const Matrix &other)
{
  for_each_entry(*this, other,
                 [](const auto &a, const auto &b) { return a + b; });
  return *this;
}
Matrix &Matrix::operator-=(const Matrix &other)
{
  for_each_entry(*this, other,
                 [](const auto &a, const auto &b) { return a - b; });
  return *this;
}
Matrix &Matrix::operator*=(const BigFloat &c)
{
  with_words(num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const Fixed_Float<L> factor = from_BigFloat<L>(c);
    const auto a = Matrix_Access::write<L>(*this);
    for_each_column(a.height, a.width, [&](const size_t j) {
      for(size_t i = 0; i < a.height; ++i)
        a(i, j) = a(i, j) * factor;
    });
  });
  return *this;
}

Matrix_View &Matrix_View::operator-=(Const_Matrix_View other)
{
  for_each_entry(*this, other,
                 [](const auto &a, const auto &b) { return a - b; });
  return *this;
}
void Copy(Const_Matrix_View A, Matrix_View B)
{
  check_same_size(A, B);
  if(Matrix_Access::overlap(A, B))
    {
      Matrix copy(A.Height(), A.Width());
      Copy(A, copy);
      Copy(copy, B);
      return;
    }
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto b = Matrix_Access::write<L>(B);
    if(a.height)
      for_each_column(a.height, a.width, [&](size_t j) {
        std::copy_n(a.column(j), a.height, b.column(j));
      });
  });
}
void Zero(Matrix_View A)
{
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::write<L>(A);
    if(a.height)
      for_each_column(a.height, a.width, [&](size_t j) {
        std::fill_n(a.column(j), a.height, Fixed_Float<L>());
      });
  });
}
void ShiftDiagonal(Matrix_View A, const BigFloat &c)
{
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const Fixed_Float<L> shift = from_BigFloat<L>(c);
    const auto a = Matrix_Access::write<L>(A);
    for(size_t i = 0; i < std::min(a.height, a.width); ++i)
      a(i, i) = a(i, i) + shift;
  });
}
void Symmetrize(Matrix_View A)
{
  SDPB_ASSERT_EQUAL(A.Height(), A.Width());
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::write<L>(A);
    for_each_column(a.height, a.width, [&](const size_t j) {
      for(size_t i = 0; i < j; ++i)
        a(i, j) = a(j, i) = ldexp(a(i, j) + a(j, i), -1);
    });
  });
}
void MakeSymmetric(const UpperOrLower uplo, Matrix_View A)
{
  SDPB_ASSERT_EQUAL(A.Height(), A.Width());
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::write<L>(A);
    for_each_column(a.height, a.width, [&](const size_t j) {
      for(size_t i = 0; i < j; ++i)
        if(uplo == UpperOrLower::UPPER)
          a(j, i) = a(i, j);
        else
          a(i, j) = a(j, i);
    });
  });
}
void EntrywiseAbs(Matrix_View A)
{
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::write<L>(A);
    for(size_t j = 0; j < a.width; ++j)
      for(size_t i = 0; i < a.height; ++i)
        a(i, j).sign = 0;
  });
}

BigFloat MaxAbs(Const_Matrix_View A)
{
  return with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    return to_BigFloat(kernels::largest_abs<L>(Matrix_Access::read<L>(A)));
  });
}
BigFloat Trace(Const_Matrix_View A)
{
  return with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    Fixed_Float<L> sum;
    for(size_t i = 0; i < std::min(a.height, a.width); ++i)
      sum = sum + a(i, i);
    return to_BigFloat(sum);
  });
}
Matrix GetDiagonal(Const_Matrix_View A)
{
  Matrix result(std::min(A.Height(), A.Width()), 1);
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto d = Matrix_Access::write<L>(result);
    for(size_t i = 0; i < d.height; ++i)
      d(i, 0) = a(i, i);
  });
  return result;
}
BigFloat Dotu(Const_Matrix_View A, Const_Matrix_View B)
{
  check_same_size(A, B);
  return with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto b = Matrix_Access::read<L>(B);
    // Added in the order of the columns, so that the sum doesn't depend on the
    // threads
    std::vector<Fixed_Float<L>> column_sums(a.width);
    for_each_column(a.height, a.width, [&](const size_t j) {
      column_sums[j]
        = kernels::strided_dot(a.column(j), 1, b.column(j), 1, int(a.height));
    });
    Fixed_Float<L> sum;
    for(const auto &column_sum : column_sums)
      sum = sum + column_sum;
    return to_BigFloat(sum);
  });
}
void Axpy(const BigFloat &alpha, Const_Matrix_View X, Matrix_View Y)
{
  SDPB_ASSERT(Matrix_Access::entrywise_safe(X, Y),
              "Overlapping input and output views");
  with_words(X.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const Fixed_Float<L> factor = from_BigFloat<L>(alpha);
    check_same_size(X, Y);
    const auto x = Matrix_Access::read<L>(X);
    const auto y = Matrix_Access::write<L>(Y);
    for_each_column(x.height, x.width, [&](const size_t j) {
      for(size_t i = 0; i < x.height; ++i)
        y(i, j) = y(i, j) + factor * x(i, j);
    });
  });
}
void ColumnDots(Const_Matrix_View A, Const_Matrix_View B, Matrix_View d)
{
  SDPB_ASSERT(!Matrix_Access::overlap(A, d) && !Matrix_Access::overlap(B, d),
              "Overlapping input and output views");
  check_same_size(A, B);
  SDPB_ASSERT_EQUAL(d.Height(), A.Width());
  SDPB_ASSERT_EQUAL(d.Width(), 1);
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto b = Matrix_Access::read<L>(B);
    const auto dots = Matrix_Access::write<L>(d);
    for_each_column(a.height, a.width, [&](const size_t j) {
      dots(j, 0)
        = kernels::strided_dot(a.column(j), 1, b.column(j), 1, int(a.height));
    });
  });
}
void SumOfHadamardProducts(const BigFloat &scale,
                           const std::vector<Hadamard_Product> &factors,
                           Matrix_View C)
{
  for(const auto &product : factors)
    {
      check_same_size(product.left, C);
      check_same_size(product.right, C);
      SDPB_ASSERT(Matrix_Access::entrywise_safe(product.left, C)
                    && Matrix_Access::entrywise_safe(product.right, C),
                  "Overlapping Hadamard product views");
    }
  with_words(C.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const Fixed_Float<L> factor = from_BigFloat<L>(scale);
    const auto c = Matrix_Access::write<L>(C);
    for_each_column(c.height, c.width, [&](const size_t j) {
      std::vector<std::pair<const Fixed_Float<L> *, const Fixed_Float<L> *>>
        columns(factors.size());
      for(size_t t = 0; t < factors.size(); ++t)
        columns[t] = {Matrix_Access::read<L>(factors.at(t).left).column(j),
                      Matrix_Access::read<L>(factors.at(t).right).column(j)};
      for(size_t i = 0; i < c.height; ++i)
        {
          int64_t exponent = kernels::zero_exponent;
          for(const auto &[a, b] : columns)
            exponent
              = std::max(exponent, int64_t(a[i].exponent) + b[i].exponent);
          Accumulator<L> sum(exponent);
          for(const auto &[a, b] : columns)
            if(!a[i].is_zero() && !b[i].is_zero())
              sum.add_product(a[i], b[i]);
          c(i, j) = factor * sum.get();
        }
    });
  });
}

namespace
{
// C := alpha op(A) b + beta C for a few columns b: dot products, because the
// work of preparing A for a product of matrices would not pay
template <int L>
void multiply_few_columns(const Orientation orientation_A,
                          const Fixed_Float<L> &alpha,
                          const kernels::Array_View<const Fixed_Float<L>> &A,
                          const kernels::Array_View<const Fixed_Float<L>> &B,
                          const Fixed_Float<L> &beta,
                          const kernels::Array_View<Fixed_Float<L>> &C)
{
  const Fixed_Float<L> minus_alpha = -alpha;
  kernels::Array<Fixed_Float<L>> b(B.height, B.width);
  for(size_t j = 0; j < B.width; ++j)
    for(size_t k = 0; k < B.height; ++k)
      b(k, j) = minus_alpha * B(k, j);
  const bool beta_is_zero = beta.is_zero();
  const auto subtract
    = [&](const size_t first, const size_t count, const auto &row) {
        kernels::subtract_product<L>(
          int(B.height), int(count), int(B.width), row,
          [&](const int j) { return b.column(j); },
          [&](const int i, const int j) {
            return beta_is_zero ? Fixed_Float<L>() : beta * C(first + i, j);
          },
          [&](const int i, const int j, const Fixed_Float<L> &x) {
            C(first + i, j) = x;
          });
      };
  constexpr size_t rows_per_task = 32;
  kernels::parallel_for_chunks(
    C.height, rows_per_task, [&](const size_t first, const size_t count) {
      if(orientation_A != Orientation::NORMAL)
        {
          subtract(first, count,
                   [&](const int i) { return A.column(first + i); });
          return;
        }
      kernels::Array<Fixed_Float<L>> rows(A.width, count);
      for(size_t k = 0; k < A.width; ++k)
        for(size_t i = 0; i < count; ++i)
          rows(k, i) = A(first + i, k);
      subtract(first, count, [&](const int i) { return rows.column(i); });
    });
}

void check_product(const Orientation orientation_A,
                   const Orientation orientation_B, Const_Matrix_View A,
                   Const_Matrix_View B, Const_Matrix_View C)
{
  SDPB_ASSERT_EQUAL(
    (orientation_A == Orientation::NORMAL ? A.Width() : A.Height()),
    (orientation_B == Orientation::NORMAL ? B.Height() : B.Width()));
  SDPB_ASSERT_EQUAL(
    C.Height(), orientation_A == Orientation::NORMAL ? A.Height() : A.Width());
  SDPB_ASSERT_EQUAL(
    C.Width(), orientation_B == Orientation::NORMAL ? B.Width() : B.Height());
  SDPB_ASSERT(!Matrix_Access::overlap(A, C) && !Matrix_Access::overlap(B, C),
              "Output of a product overlaps an input");
}

// Gemm, or Trrk if a triangle is given
template <int L>
void multiply_by_residues(const std::optional<UpperOrLower> uplo,
                          const Orientation orientation_A,
                          const Orientation orientation_B,
                          const BigFloat &alpha, Const_Matrix_View A,
                          Const_Matrix_View B, const BigFloat &beta,
                          Matrix_View C)
{
  const Residues_Of vectors_A
    = orientation_A == Orientation::NORMAL ? Residues_Of::rows
                                           : Residues_Of::columns,
    vectors_B = orientation_B == Orientation::NORMAL ? Residues_Of::columns
                                                     : Residues_Of::rows;
  const auto left = Matrix_Access::residues<L>(
               A, vectors_A, kernels::digits_with_guard_word<L>),
             right = Matrix_Access::residues<L>(
               B, vectors_B, kernels::digits_with_guard_word<L>);
  const auto c = Matrix_Access::write<L>(C);
  // One word more than the factors have, for the sum with beta C
  const Fixed_Float<L + 1> a = from_BigFloat<L + 1>(alpha),
                           b = from_BigFloat<L + 1>(beta);
  const bool beta_is_zero = b.is_zero();
  const auto store
    = [&](const size_t i, const size_t j, const Fixed_Float<L + 1> &sum) {
        Fixed_Float<L + 1> entry = a * sum;
        if(!beta_is_zero)
          entry = entry + b * kernels::convert<L + 1>(c(i, j));
        c(i, j) = kernels::convert<L>(entry);
      };
  if(!uplo)
    kernels::residue_product<L + 1>(*left, *right, store);
  else if(*uplo == UpperOrLower::UPPER)
    kernels::residue_product<L + 1>(*left, *right, store,
                                    kernels::Entries::upper_triangle);
  else // The upper triangle of the transposed product
    kernels::residue_product<L + 1>(
      *right, *left,
      [&](const size_t j, const size_t i, const Fixed_Float<L + 1> &sum) {
        store(i, j, sum);
      },
      kernels::Entries::upper_triangle);
}
}

void Gemm(const Orientation orientation_A, const Orientation orientation_B,
          const BigFloat &alpha, Const_Matrix_View A, Const_Matrix_View B,
          const BigFloat &beta, Matrix_View C)
{
  check_product(orientation_A, orientation_B, A, B, C);
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    if(orientation_B == Orientation::NORMAL && B.Width() < 4)
      {
        multiply_few_columns<L>(
          orientation_A, from_BigFloat<L>(alpha), Matrix_Access::read<L>(A),
          Matrix_Access::read<L>(B), from_BigFloat<L>(beta),
          Matrix_Access::write<L>(C));
        return;
      }
    multiply_by_residues<L>(std::nullopt, orientation_A, orientation_B, alpha,
                            A, B, beta, C);
  });
}

void Trrk(const UpperOrLower uplo, const Orientation orientation_A,
          const Orientation orientation_B, const BigFloat &alpha,
          Const_Matrix_View A, Const_Matrix_View B, const BigFloat &beta,
          Matrix_View C)
{
  check_product(orientation_A, orientation_B, A, B, C);
  SDPB_ASSERT_EQUAL(C.Height(), C.Width());
  with_words(A.num_words(), [&](auto words) {
    multiply_by_residues<decltype(words)::value>(
      uplo, orientation_A, orientation_B, alpha, A, B, beta, C);
  });
}
namespace
{
// The nonzeros of a symmetric matrix, row after row, from those of its
// upper triangle.
template <int L> struct Sparse_Rows
{
  std::vector<int> begin; // of each row, and the end of the last one
  std::vector<int> columns;
  std::vector<Fixed_Float<L>> values;

  Sparse_Rows(const std::vector<Sparse_Entry> &upper, const int64_t height)
      : begin(height + 1, 0)
  {
    SDPB_ASSERT(upper.size() <= INT_MAX / 2, SDPB_DEBUG_STRING(upper.size()));
    for(const auto &[i, j, value] : upper)
      {
        SDPB_ASSERT(0 <= i && i <= j && j < height, SDPB_DEBUG_STRING(i),
                    SDPB_DEBUG_STRING(j), SDPB_DEBUG_STRING(height));
        ++begin[i + 1];
        if(i != j)
          ++begin[j + 1];
      }
    for(int64_t i = 0; i < height; ++i)
      begin[i + 1] += begin[i];
    columns.resize(begin.back());
    values.resize(begin.back());
    std::vector<int> next(begin.begin(), begin.end() - 1);
    const auto append
      = [&](int64_t i, int64_t j, const Fixed_Float<L> &value) {
          const int position = next[i]++;
          columns[position] = int(j);
          values[position] = value;
        };
    for(const auto &[i, j, value] : upper)
      {
        const auto x = from_BigFloat<L>(value);
        append(i, j, x);
        if(i != j)
          append(j, i, x);
      }
  }
};
}

void SparseSymm(const std::vector<Sparse_Entry> &A, Const_Matrix_View B,
                Matrix_View C)
{
  SDPB_ASSERT(!Matrix_Access::overlap(B, C),
              "Sparse product output overlaps the input");
  check_same_size(B, C);
  with_words(B.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const Sparse_Rows<L> a(A, B.Height());
    const auto b = Matrix_Access::read<L>(B);
    const auto c = Matrix_Access::write<L>(C);
    for_each_column(a.values.size(), c.width, [&](const size_t j) {
      for(size_t i = 0; i < c.height; ++i)
        {
          const int first = a.begin[i];
          c(i, j) = kernels::sparse_dot<L>(
            a.values.data() + first, a.columns.data() + first, b.column(j),
            a.begin[i + 1] - first);
        }
    });
  });
}

namespace
{
void check_weighted_gram(Const_Matrix_View A, Const_Matrix_View d,
                         Matrix_View C)
{
  SDPB_ASSERT_EQUAL(A.Width(), d.Height());
  SDPB_ASSERT_EQUAL(d.Width(), 1);
  SDPB_ASSERT_EQUAL(C.Height(), A.Height());
  SDPB_ASSERT_EQUAL(C.Width(), A.Height());
  SDPB_ASSERT(!Matrix_Access::overlap(A, C) && !Matrix_Access::overlap(d, C),
              "Weighted Gram output overlaps an input");
}
}

void WeightedGram(const BigFloat &alpha, Const_Matrix_View A,
                  Const_Matrix_View d, const BigFloat &beta, Matrix_View C)
{
  check_weighted_gram(A, d, C);
  if(!A.Height())
    return;
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto weights = Matrix_Access::read<L>(d);
    const auto c = Matrix_Access::write<L>(C);
    // The two factors can have their largest entries at different
    // sample points. Move a power of two from each column into the
    // other factor before converting either to integers.
    kernels::Array<Fixed_Float<L>> left(a.height, a.width),
      right(a.width, a.height);
    for(size_t k = 0; k < a.width; ++k)
      {
        const auto largest
          = kernels::largest_abs<L>(a.block(0, k, a.height, 1));
        const int exponent = largest.is_zero() ? 0 : largest.exponent;
        for(size_t i = 0; i < a.height; ++i)
          {
            left(i, k) = ldexp(a(i, k), -exponent);
            right(k, i) = ldexp(weights(k, 0) * a(i, k), exponent);
          }
      }
    constexpr int digits = kernels::digits_with_guard_word<L>;
    const auto scale = from_BigFloat<L + 1>(alpha);
    const auto previous = from_BigFloat<L + 1>(beta);
    kernels::residue_product<L + 1>(
      Residue_Matrix(Residues_Of::rows, digits,
                     kernels::Array_View<const Fixed_Float<L>>(left.view())),
      Residue_Matrix(Residues_Of::columns, digits,
                     kernels::Array_View<const Fixed_Float<L>>(right.view())),
      [&](size_t i, size_t j, const Fixed_Float<L + 1> &sum) {
        auto entry = scale * sum;
        if(!previous.is_zero())
          entry = entry + previous * kernels::convert<L + 1>(c(i, j));
        c(i, j) = kernels::convert<L>(entry);
      });
  });
}

void WeightedGramByTerms(const BigFloat &alpha, Const_Matrix_View A,
                         Const_Matrix_View d, const BigFloat &beta,
                         Matrix_View C)
{
  check_weighted_gram(A, d, C);
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto weights = Matrix_Access::read<L>(d);
    const auto c = Matrix_Access::write<L>(C);
    const auto scale = from_BigFloat<L>(alpha);
    const auto previous = from_BigFloat<L>(beta);
    const auto rows = kernels::transposed<L>(a);
    for_each_column(c.height * a.width, c.width, [&](size_t j) {
      std::vector<Fixed_Float<L>> scaled(a.width);
      for(size_t k = 0; k < a.width; ++k)
        scaled[k] = scale * (weights(k, 0) * a(j, k));
      for(size_t i = 0; i < c.height; ++i)
        {
          const auto start
            = previous.is_zero() ? Fixed_Float<L>() : previous * c(i, j);
          c(i, j) = kernels::add_strided_dot<L>(
            start, rows.column(i), 1, scaled.data(), 1, int(a.width));
        }
    });
  });
}

void SubtractQuadraticForms(Const_Matrix_View A, Const_Matrix_View Y,
                            Matrix_View d)
{
  SDPB_ASSERT_EQUAL(d.Height(), A.Width());
  SDPB_ASSERT_EQUAL(d.Width(), 1);
  SDPB_ASSERT_EQUAL(Y.Height(), A.Height());
  SDPB_ASSERT_EQUAL(Y.Width(), A.Height());
  SDPB_ASSERT(!Matrix_Access::overlap(A, d) && !Matrix_Access::overlap(Y, d),
              "Quadratic forms output overlaps an input");
  if(!A.Height() || !A.Width())
    return;
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    const auto rows = kernels::transposed<L>(Matrix_Access::read<L>(Y));
    const auto result = Matrix_Access::write<L>(d);
    for_each_column(a.height * a.height, a.width, [&](size_t k) {
      std::vector<Fixed_Float<L>> product(a.height);
      const auto *q = a.column(k);
      for(size_t i = 0; i < a.height; ++i)
        product[i]
          = kernels::strided_dot<L>(rows.column(i), 1, q, 1, int(a.height));
      auto &entry = result(k, 0);
      entry = kernels::subtract_strided_dot<L>(entry, q, 1, product.data(), 1,
                                               int(a.height));
    });
  });
}

void Syrk(Const_Matrix_View A, Matrix_View C)
{
  SDPB_ASSERT(!Matrix_Access::overlap(A, C), "Syrk output overlaps the input");
  SDPB_ASSERT_EQUAL(A.Width(), C.Height());
  SDPB_ASSERT_EQUAL(A.Width(), C.Width());
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    kernels::gram_matrix<L>(Matrix_Access::read<L>(A),
                            Matrix_Access::write<L>(C));
  });
}

void Gemv(Orientation orientation_A, const BigFloat &alpha,
          Const_Matrix_View A, Const_Matrix_View x, const BigFloat &beta,
          Matrix_View y)
{
  SDPB_ASSERT_EQUAL(x.Width(), 1);
  Gemm(orientation_A, Orientation::NORMAL, alpha, A, x, beta, y);
}
void lower_triangular_solve(const Matrix &L, Matrix &b)
{
  SDPB_ASSERT_EQUAL(b.Width(), 1);
  // Each block of rows subtracts the part that is solved already, by dot
  // products. The solve for several columns would prepare L for products of
  // matrices, which doesn't pay here.
  constexpr int64_t rows_at_once = kernels::loop_order;
  for(int64_t first = 0; first < L.Height(); first += rows_at_once)
    {
      const int64_t count = std::min(rows_at_once, L.Height() - first);
      if(first > 0)
        Gemv(Orientation::NORMAL, BigFloat(-1),
             LockedView(L, first, 0, count, first),
             LockedView(b, 0, 0, first, 1), BigFloat(1),
             View(b, first, 0, count, 1));
      with_words(b.num_words(), [&](auto words) {
        constexpr int W = decltype(words)::value;
        kernels::solve_lower<W>(
          Matrix_Access::read<W>(L).block(first, first, count, count),
          Matrix_Access::write<W>(b).block(first, 0, count, 1));
      });
    }
}
BigFloat cholesky_condition_number(const Matrix &factor)
{
  SDPB_ASSERT_EQUAL(factor.Height(), factor.Width());
  return with_words(factor.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto entries = Matrix_Access::read<decltype(words)::value>(factor);
    for(size_t i = 0; i < entries.height; ++i)
      SDPB_ASSERT(!entries(i, i).is_zero() && !entries(i, i).sign,
                  "Nonpositive Cholesky diagonal");
    return to_BigFloat(
      kernels::condition_number<L>(Matrix_Access::read<L>(factor)));
  });
}
void AllReduce(Matrix &A, const mpi::Comm &comm)
{
  const int num_ranks = mpi::Size(comm);
  if(num_ranks == 1)
    return;
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const size_t size = A.AllocatedMemory();
    SDPB_ASSERT(size <= INT_MAX / sizeof(Fixed_Float<L>),
                "AllReduce matrix exceeds the MPI byte count",
                SDPB_DEBUG_STRING(size));

    std::vector<Fixed_Float<L>> all(size * num_ranks);
    MPI_Allgather(Matrix_Access::read<L>(A).data,
                  int(size * sizeof(Fixed_Float<L>)), MPI_BYTE, all.data(),
                  int(size * sizeof(Fixed_Float<L>)), MPI_BYTE, comm.comm);
    const auto a = Matrix_Access::write<L>(A);
    // In the order of the ranks, so that all get the same bits
    for(size_t e = 0; e < size; ++e)
      {
        Fixed_Float<L> sum;
        for(int rank = 0; rank < num_ranks; ++rank)
          sum = sum + all[e + rank * size];
        a(e % a.height, e / a.height) = sum;
      }
  });
}
void Broadcast(Matrix &A, const int root, const mpi::Comm &comm)
{
  int64_t size[] = {A.Height(), A.Width()};
  mpi::Broadcast(size, 2, root, comm);
  if(mpi::Rank(comm) != root)
    A = Matrix(size[0], size[1]);
  with_words(A.num_words(), [&](auto words) {
    using Number = Fixed_Float<decltype(words)::value>;
    const auto a = Matrix_Access::write<decltype(words)::value>(A);
    // MPI counts with an int, so one column at a time
    for(size_t j = 0; j < a.width; ++j)
      mpi::Broadcast(reinterpret_cast<byte *>(a.column(j)),
                     a.height * sizeof(Number), root, comm);
  });
}

Matrix Sum(const std::vector<Matrix> &columns, const int64_t height)
{
  for(const auto &column : columns)
    {
      SDPB_ASSERT_EQUAL(column.Height(), height);
      SDPB_ASSERT_EQUAL(column.Width(), 1);
    }
  Matrix result(height, 1);
  Zero(result);
  // By rows, since there are more rows than threads, and one row's terms are
  // always added in the same order
  constexpr size_t rows_per_task = 64;
  with_words(result.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto sums = Matrix_Access::write<L>(result);
    kernels::parallel_for_chunks(
      height, rows_per_task, [&](const size_t first, const size_t count) {
        for(const auto &column : columns)
          {
            const auto terms = Matrix_Access::read<L>(column);
            for(size_t i = first; i < first + count; ++i)
              sums(i, 0) = sums(i, 0) + terms(i, 0);
          }
      });
  });
  return result;
}
}

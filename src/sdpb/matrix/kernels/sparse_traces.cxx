#include "sdpb/matrix/kernels/sparse_traces.hxx"

#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"

#include <atomic>
#include <climits>
#include <memory>
#include <numeric>

// The traces are computed by residues (Residue_Basis.hxx).
//
// Write A = D_A A' D_A and B = D_B B' D_B with diagonal powers of two.
// For U_q = A F_q B, S_pq = Tr(F_p U_q) = sum_(i,j) F_p(i,j) U_q(j,i).
// For i < j use U_q(j,i) + U_q(i,j), since only the upper triangle is stored.
//
// For each q the matrix U_q = A F_q B is formed as two products, of which the
// first is sparse. Then S_pq is a sum over the nonzeros of F_p. For all p and
// many q together, these sums are the product of a sparse and a dense matrix.
// So one entry of F_p multiplies a vector that has an entry of U_q for each of
// num_lanes different q.
//
// As in residue_product.hxx, the factors of a sum of products are integers in
// a unit that belongs to the sum, and the sum of the integers is exact. The
// entries of A, B and F can have very different sizes. Take powers of two
// out of A and B, and multiply them into F.
namespace Sdpb::kernels
{
namespace
{
// Columns of the dense factor that a sparse one multiplies at a time
constexpr size_t num_lanes = 32;

// sums[lane] += sum_k x[k] Y(lane, index[k]) for k < count < max_exact_terms,
// where Y has the leading dimension ld
inline void
add_sparse_products(const float *x, const int *index, const size_t count,
                    const float *Y, const size_t ld, double *sums)
{
#if defined(__AVX2__) && defined(__FMA__)
  // Eight sums in registers keep both multipliers busy
  constexpr int num_vectors = 8;
  static_assert(num_lanes == 4 * num_vectors);
  __m256d sum[num_vectors];
#pragma GCC unroll 8
  for(int v = 0; v < num_vectors; ++v)
    sum[v] = _mm256_loadu_pd(sums + 4 * v);
  for(size_t k = 0; k < count; ++k)
    {
      const __m256d x_k = _mm256_set1_pd(double(x[k]));
      const float *y = Y + ld * index[k];
#pragma GCC unroll 8
      for(int v = 0; v < num_vectors; ++v)
        sum[v] = _mm256_fmadd_pd(x_k, _mm256_cvtps_pd(_mm_loadu_ps(y + 4 * v)),
                                 sum[v]);
    }
#pragma GCC unroll 8
  for(int v = 0; v < num_vectors; ++v)
    _mm256_storeu_pd(sums + 4 * v, sum[v]);
#else
  for(size_t k = 0; k < count; ++k)
    for(size_t lane = 0; lane < num_lanes; ++lane)
      sums[lane] += double(x[k]) * Y[lane + ld * index[k]];
#endif
}

// The same for any count. num_terms products have been added since the sums
// were reduced.
inline void add_sparse_products(const Residue_Basis &basis, const int prime,
                                const float *x, const int *index, size_t count,
                                const float *Y, const size_t ld, double *sums,
                                int &num_terms)
{
  while(count > 0)
    {
      if(num_terms == max_exact_terms - 1)
        {
          reduce(basis, prime, num_lanes, sums);
          num_terms = 0;
        }
      const size_t now
        = std::min(count, size_t(max_exact_terms - 1 - num_terms));
      add_sparse_products(x, index, now, Y, ld, sums);
      num_terms += int(now);
      x += now;
      index += now;
      count -= now;
    }
}

// The residues of get(0) .. get(count - 1), one factor of a sum of products,
// in the unit of the largest. residues(k, prime) has the leading dimension ld.
// Returns the exponent of the largest.
template <int L, class Get>
int32_t
to_residues_in_common_unit(const Residue_Basis &basis, const size_t count,
                           const Get &get, float *residues, const size_t ld)
{
  Scratch scratch;
  Fixed_Float<L> *x = scratch.get<Fixed_Float<L>>(count);
  int32_t exponent = zero_exponent;
  for(size_t k = 0; k < count; ++k)
    {
      x[k] = get(k);
      exponent = std::max(exponent, x[k].exponent);
    }
  // A longer sum than the basis allows for gets a larger unit.
  for(size_t terms = size_t(1) << log2_max_terms; terms < count; terms *= 2)
    ++exponent;

  constexpr size_t piece = 64;
  double *digits = scratch.get<double>(piece * basis.num_digits),
         *computed = scratch.get<double>(piece * basis.num_primes);
  for(size_t first = 0; first < count; first += piece)
    {
      const size_t size = std::min(piece, count - first);
      for(size_t k = 0; k < size; ++k)
        write_digits(x[first + k], exponent, basis, digits + k, size);
      digits_to_residues(basis, 0, basis.num_primes, size, digits, size,
                         computed, size);
      for(int prime = 0; prime < basis.num_primes; ++prime)
        std::copy_n(computed + size * prime, size,
                    residues + first + ld * prime);
    }
  return exponent;
}

// Sums of products from their residues(k, prime), k < count, which include the
// cofactors. exponent is the sum of the exponents of the two factors' units.
template <int L>
void sums_from_residues(const Residue_Basis &basis, const size_t count,
                        const float *residues, const size_t ld,
                        const int64_t exponent, Fixed_Float<L> *x)
{
  const int num_result_digits = basis.num_result_digits;
  const int64_t unit = basis.log2_unit_of_result();
  Scratch scratch;
  double *quotients = scratch.get<double>(count),
         *sums = scratch.get<double>(count * num_result_digits);
  std::fill_n(quotients, count, 0.0);
  std::fill_n(sums, count * num_result_digits, 0.0);
  add_result_digits(basis, 0, basis.num_primes, count, residues, ld, quotients,
                    sums, count);
  finish_result_digits(basis, count, quotients, sums, count);
  read_digits<L>(num_result_digits, count, sums, count, unit + exponent, x);
}

// The rows of a symmetric matrix that have a nonzero, from those of its upper
// triangle
struct Nonzero_Rows
{
  std::vector<int> rows;
  std::vector<int> begin; // of each such row, and the end of the last one
  std::vector<int> columns;
  std::vector<const BigFloat *> values;

  Nonzero_Rows(const std::vector<Sparse_Entry> &upper, const size_t height)
  {
    SDPB_ASSERT(upper.size() <= INT_MAX / 2, SDPB_DEBUG_STRING(upper.size()));
    std::vector<int> next(height, 0); // first the number of nonzeros
    for(const auto &entry : upper)
      {
        ++next[entry.row];
        if(entry.row != entry.column)
          ++next[entry.column];
      }
    int end = 0;
    for(size_t i = 0; i < height; ++i)
      {
        const int count = next[i];
        next[i] = end;
        if(count == 0)
          continue;
        rows.push_back(int(i));
        begin.push_back(end);
        end += count;
      }
    begin.push_back(end);
    columns.resize(end);
    values.resize(end);
    const auto append
      = [&](const int64_t i, const int64_t j, const BigFloat &value) {
          columns[next[i]] = int(j);
          values[next[i]] = &value;
          ++next[i];
        };
    for(const auto &[i, j, value] : upper)
      {
        append(i, j, value);
        if(i != j)
          append(j, i, value);
      }
  }
};

// body(0) .. body(count - 1) as tasks, for count > 0. The one that ends last
// calls then(), so no thread waits for the others.
template <class Body, class Then>
void run_then(Task_Group &tasks, const size_t count, const Body &body,
              const Then &then)
{
  const auto num_left = std::make_shared<std::atomic<size_t>>(count);
  for(size_t i = 0; i < count; ++i)
    tasks.run([=] {
      body(i);
      if(--*num_left == 0)
        then();
    });
}

template <int L> class Sparse_Traces
{
  const std::vector<const std::vector<Sparse_Entry> *> &F;
  const Scaled_Left_Factor &A;
  const Residue_Basis &basis;
  // Precision varies from step to step. Reserve the same space as in a
  // full step so the pool reuses its large arrays instead of keeping a
  // set for each size. Only the first basis.num_primes columns are used.
  const size_t prime_capacity;
  const size_t n; // height of the matrices
  // log2 of sqrt(B_jj), and B(j, k) without them. Zeros fill up the rows to a
  // multiple of num_lanes. B is symmetric, so column k also stands for row k.
  std::vector<int32_t> log2_sqrt_B_diagonal;
  Residue_Matrix B_scaled;
  // The entries of the upper triangle where some F_k has a nonzero
  struct Position
  {
    int row, column;
  };
  std::vector<Position> positions;
  // The nonzeros of all F_k, one matrix after the other. index is that of the
  // position, and increases within a matrix.
  struct Nonzeros_Of_F
  {
    std::vector<size_t> begin{0};
    std::vector<int> index;
    Array<float> residues;          // (nonzero, prime)
    std::vector<int32_t> exponents; // of the unit for each F_k
  } nonzeros;

  // log2 of the size of U(i, j) + U(j, i), where U = A F B, for F with entries
  // of size 1
  [[nodiscard]] int32_t log2_size_of_U(const Position &at) const
  {
    const auto &a = A.log2_sqrt_diagonal;
    return std::max(a[at.row] + log2_sqrt_B_diagonal[at.column],
                    a[at.column] + log2_sqrt_B_diagonal[at.row]);
  }

public:
  // Each F_k has its nonzeros in the upper triangle, each of them once.
  // The arguments must stay as long as this object.
  Sparse_Traces(const std::vector<const std::vector<Sparse_Entry> *> &F,
                const size_t capacity, const Scaled_Left_Factor &A,
                const Array_View<const Fixed_Float<L>> &B)
      : F(F),
        A(A),
        basis(A.matrix.basis()),
        prime_capacity(
          residue_basis(digit_bits * digits_with_guard_word<L>, log2_max_terms)
            .num_primes),
        n(B.height),
        log2_sqrt_B_diagonal(n)
  {
    SDPB_ASSERT(size_t(basis.num_primes) <= prime_capacity,
                SDPB_DEBUG_STRING(basis.num_primes),
                SDPB_DEBUG_STRING(prime_capacity));
    for(size_t j = 0; j < n; ++j)
      log2_sqrt_B_diagonal[j] = half_rounded_up(B(j, j).exponent);
    Array<Fixed_Float<L>> scaled((n + num_lanes - 1) / num_lanes * num_lanes,
                                 n);
    for(size_t k = 0; k < n; ++k)
      for(size_t j = 0; j < scaled.height(); ++j)
        scaled(j, k) = j < n ? ldexp(B(j, k), -log2_sqrt_B_diagonal[j]
                                                - log2_sqrt_B_diagonal[k])
                             : Fixed_Float<L>();
    B_scaled = Residue_Matrix(Residues_Of::columns,
                              Residue_Matrix::Bits{basis.num_bits},
                              Array_View<const Fixed_Float<L>>(scaled.view()));

    // Number the positions that are used, column by column
    Array<int> numbers(n, n);
    std::fill_n(numbers.data(), numbers.size(), 0);
    for(const auto *matrix : F)
      {
        nonzeros.begin.push_back(nonzeros.begin.back() + matrix->size());
        for(const auto &[i, j, value] : *matrix)
          {
            SDPB_ASSERT(0 <= i && i <= j && j < int64_t(n),
                        SDPB_DEBUG_STRING(i), SDPB_DEBUG_STRING(j),
                        SDPB_DEBUG_STRING(n));
            numbers(i, j) = 1;
          }
      }
    for(size_t j = 0; j < n; ++j)
      for(size_t i = 0; i <= j; ++i)
        if(numbers(i, j))
          {
            numbers(i, j) = int(positions.size());
            positions.push_back({int(i), int(j)});
          }

    nonzeros.exponents.resize(F.size());
    nonzeros.index.resize(nonzeros.begin.back());
    SDPB_ASSERT(capacity >= nonzeros.begin.back(), "Too few residue rows");
    nonzeros.residues = Array<float>(capacity, prime_capacity);
    parallel_pieces(F.size(), [&](const size_t k) {
      std::vector<const Sparse_Entry *> entries;
      for(const auto &entry : *F[k])
        entries.push_back(&entry);
      const auto number = [&](const Sparse_Entry *entry) {
        return numbers(entry->row, entry->column);
      };
      std::sort(
        entries.begin(), entries.end(),
        [&](const auto *x, const auto *y) { return number(x) < number(y); });
      std::transform(entries.begin(), entries.end(),
                     nonzeros.index.begin() + nonzeros.begin[k], number);
      nonzeros.exponents[k] = to_residues_in_common_unit<L>(
        basis, entries.size(),
        [&](const size_t t) {
          return ldexp(
            from_BigFloat<L>(entries[t]->value),
            log2_size_of_U(positions[nonzeros.index[nonzeros.begin[k] + t]]));
        },
        nonzeros.residues.data() + nonzeros.begin[k],
        nonzeros.residues.height());
    });
  }

  // Estimate cancellation in one block before adding it to S. Let f_p
  // bound the sum of the magnitudes of D_A F_p D_B. Each nonzero counts
  // at most twice. The error in S_pq scales as f_p f_q, so the largest
  // f_p^2/S_pp covers off-diagonal entries as well (Cauchy-Schwarz).
  [[nodiscard]] int64_t
  lost_bits(const size_t p, const Fixed_Float<L> &diagonal) const
  {
    if(diagonal.is_zero() || diagonal.sign)
      return digit_bits * digits_with_guard_word<L>;
    int64_t log2_f = nonzeros.exponents[p] + 1;
    for(size_t count = F[p]->size() - 1; count; count >>= 1)
      ++log2_f;
    return std::max<int64_t>(0, 2 * log2_f - diagonal.exponent + 1);
  }

  // The groups of q that remain: next, next + step, ... starting at first_q
  struct Remaining_Groups
  {
    std::atomic<size_t> next;
    const size_t step, first_q;
  };
  // store(p, q, S_pq) for p <= q and num_lanes values of q at a time, as tasks.
  // When a group of q is done, the next one starts, the last q first, since
  // they have the most p before them. Different tasks store different entries.
  // This object, remaining and store must stay until the tasks have ended.
  template <class Store>
  void start_group(Task_Group &tasks, Remaining_Groups &remaining,
                   const Store &store) const
  {
    const size_t number = remaining.next.fetch_add(remaining.step);
    const size_t groups
      = (F.size() - remaining.first_q + num_lanes - 1) / num_lanes;
    if(number >= groups)
      return;
    const auto group = std::make_shared<Group>();
    group->first_q = remaining.first_q + num_lanes * (groups - 1 - number);
    group->end_q = std::min(F.size(), group->first_q + num_lanes);
    const size_t num_q = group->end_q - group->first_q;
    group->U = Array<Fixed_Float<L>>(positions.size(), num_q);
    group->U_exponents.resize(num_q);

    // Each stage starts the next: U, its residues, the sums, the next group.
    const auto start_next = [=, &tasks, &remaining, &store] {
      group->U_residues = Array<float>();
      start_group(tasks, remaining, store);
    };
    const auto start_sums = [=, &tasks, &store] {
      group->U = Array<Fixed_Float<L>>();
      // Enough p for a position's vector to be used several times
      constexpr size_t tile = 32;
      run_then(
        tasks, (group->end_q + tile - 1) / tile,
        [=, &store](const size_t t) {
          compute_tile(t * tile, std::min(group->end_q, (t + 1) * tile),
                       *group, store);
        },
        start_next);
    };
    const auto start_residues = [=, &tasks] {
      constexpr size_t piece = 256;
      group->U_residues
        = Array<float>(num_lanes * positions.size(), prime_capacity);
      run_then(
        tasks, (positions.size() + piece - 1) / piece,
        [=](const size_t t) {
          to_residues_by_lanes(
            t * piece, std::min(positions.size(), (t + 1) * piece), *group);
        },
        start_sums);
    };
    run_then(
      tasks, num_q,
      [=](const size_t lane) {
        Fixed_Float<L> *u = group->U.column(lane);
        compute_U(*F[group->first_q + lane], u);
        int32_t exponent = zero_exponent;
        for(size_t k = 0; k < positions.size(); ++k)
          exponent = std::max(exponent, u[k].exponent);
        group->U_exponents[lane] = exponent;
      },
      start_residues);
  }

private:
  // Some values of q while their part of S is computed
  struct Group
  {
    size_t first_q, end_q;
    // (position, lane): U(i, j) + U(j, i) in units of 2^log2_size_of_U().
    // An entry above the diagonal of F_p stands for two.
    Array<Fixed_Float<L>> U;
    std::vector<int32_t> U_exponents; // of the largest entry for each lane
    Array<float> U_residues;          // (lane, position, prime)
  };

  // V := D F B for A = D A' D: num_strip columns from first on, without the rows
  // of F that are zero. F_residues and F_exponents: the residues of F's rows and
  // the exponents of their units
  void
  multiply_by_B(const Nonzero_Rows &F_q, const Array<float> &F_residues,
                const std::vector<int32_t> &F_exponents, const size_t first,
                const size_t num_strip, Array<Fixed_Float<L>> &V) const
  {
    const size_t num_rows = F_q.rows.size(), num_primes = basis.num_primes;
    Scratch scratch;
    // (lane, prime, row)
    float *products = scratch.get<float>(num_lanes * num_primes * num_rows);
    // For num_lanes columns of B, the residues modulo one prime fit into the
    // first cache
    for(size_t strip = 0; strip < num_strip && first + strip < n;
        strip += num_lanes)
      {
        for(size_t prime = 0; prime < num_primes; ++prime)
          for(size_t i = 0; i < num_rows; ++i)
            {
              double sums[num_lanes] = {};
              int num_terms = 0;
              add_sparse_products(
                basis, int(prime), F_residues.column(prime) + F_q.begin[i],
                F_q.columns.data() + F_q.begin[i],
                F_q.begin[i + 1] - F_q.begin[i],
                B_scaled.residues.column(prime) + first + strip,
                B_scaled.inner, sums, num_terms);
              reduce_with_cofactor(basis, int(prime), num_lanes, sums);
              std::copy_n(sums, num_lanes,
                          products + num_lanes * (prime + num_primes * i));
            }
        for(size_t i = 0; i < num_rows; ++i)
          {
            Fixed_Float<L> row[num_lanes];
            sums_from_residues<L>(basis, num_lanes,
                                  products + num_lanes * num_primes * i,
                                  num_lanes, F_exponents[i], row);
            for(size_t lane = 0; lane < std::min(num_lanes, n - first - strip);
                ++lane)
              V(i, strip + lane)
                = ldexp(row[lane], log2_sqrt_B_diagonal[first + strip + lane]
                                     + A.row_exponents[F_q.rows[i]]);
          }
      }
  }

  // u[k] = U(i, j) + U(j, i) at each position (i, j), or U(i, i), in units of
  // 2^log2_size_of_U(), for U = A F B
  void compute_U(const std::vector<Sparse_Entry> &F_q, Fixed_Float<L> *u) const
  {
    const Nonzero_Rows F_rows(F_q, n);
    const size_t num_rows = F_rows.rows.size();
    Array<float> F_residues(F_rows.columns.size(), prime_capacity);
    std::vector<int32_t> F_exponents(num_rows);
    for(size_t i = 0; i < num_rows; ++i)
      F_exponents[i] = to_residues_in_common_unit<L>(
        basis, F_rows.begin[i + 1] - F_rows.begin[i],
        [&](const size_t t) {
          const int k = F_rows.columns[F_rows.begin[i] + t];
          return ldexp(from_BigFloat<L>(*F_rows.values[F_rows.begin[i] + t]),
                       log2_sqrt_B_diagonal[k] + B_scaled.exponents[k]);
        },
        F_residues.data() + F_rows.begin[i], F_residues.height());

    // A strip of columns goes from F to U while its numbers are in the cache
    constexpr size_t num_strip = 2 * num_lanes, tile_height = 256;
    Array<Fixed_Float<L>> U(n, n), // in units of 2^(row exponents of A)
      V(num_rows, num_strip);
    Residue_Matrix V_residues;
    V_residues.inner = num_rows;
    V_residues.outer = num_strip;
    V_residues.num_bits = basis.num_bits;
    V_residues.residues = Array<float>(num_rows * num_strip, prime_capacity);
    V_residues.exponents.resize(num_strip);
    V_residues.begin.assign(num_strip, 0);
    V_residues.end.assign(num_strip, num_rows);
    for(size_t first = 0; first < n; first += num_strip)
      {
        const size_t width = std::min(num_strip, n - first);
        multiply_by_B(F_rows, F_residues, F_exponents, first, num_strip, V);
        for(size_t j = 0; j < width; ++j)
          V_residues.exponents[j] = to_residues_in_common_unit<L>(
            basis, num_rows, [&](const size_t i) { return V(i, j); },
            V_residues.residues.data() + num_rows * j,
            V_residues.residues.height());
        for(size_t i = 0; i < n; i += tile_height)
          product_tile<L>(
            A.matrix, V_residues, i, std::min(n, i + tile_height), 0, width,
            [&](const size_t row, const size_t j,
                const Fixed_Float<L> &value) { U(row, first + j) = value; },
            Entries::all, &F_rows.rows);
      }
    for(size_t k = 0; k < positions.size(); ++k)
      {
        const auto [i, j] = positions[k];
        const int32_t log2_size = log2_size_of_U(positions[k]);
        u[k] = ldexp(U(i, j), A.row_exponents[i] - log2_size);
        if(i != j)
          u[k] = u[k] + ldexp(U(j, i), A.row_exponents[j] - log2_size);
      }
  }

  // The residues of U at the positions first .. end - 1. Those of one position
  // for all lanes are made together, since they are neighbors in memory.
  void to_residues_by_lanes(const size_t first, const size_t end,
                            Group &group) const
  {
    const auto &U = group.U;
    const size_t num_digits = basis.num_digits, num_primes = basis.num_primes;
    Scratch scratch;
    double *digits = scratch.get<double>(num_lanes * num_digits),
           *computed = scratch.get<double>(num_lanes * num_primes);
    std::fill_n(digits, num_lanes * num_digits, 0.0);
    for(size_t k = first; k < end; ++k)
      {
        for(size_t lane = 0; lane < U.width(); ++lane)
          write_digits(U(k, lane), group.U_exponents[lane], basis,
                       digits + lane, num_lanes);
        digits_to_residues(basis, 0, int(num_primes), num_lanes, digits,
                           num_lanes, computed, num_lanes);
        for(size_t prime = 0; prime < num_primes; ++prime)
          std::copy_n(computed + num_lanes * prime, num_lanes,
                      group.U_residues.column(prime) + num_lanes * k);
      }
  }

  // S_pq for first_p <= p < end_p, p <= q
  template <class Store>
  void compute_tile(const size_t first_p, const size_t end_p,
                    const Group &group, const Store &store) const
  {
    // The vectors of so many positions fit into half of the second cache
    constexpr int positions_in_cache = 2048;
    const size_t height = end_p - first_p, num_primes = basis.num_primes;
    Scratch scratch;
    // (p, prime, lane)
    float *products = scratch.get<float>(height * num_primes * num_lanes);
    double *sums = scratch.get<double>(num_lanes * height);
    size_t *next = scratch.get<size_t>(height);
    int *num_terms = scratch.get<int>(height);
    for(size_t prime = 0; prime < num_primes; ++prime)
      {
        std::fill_n(sums, num_lanes * height, 0.0);
        std::fill_n(num_terms, height, 0);
        std::copy_n(nonzeros.begin.begin() + first_p, height, next);
        for(size_t end_position = 0; end_position < positions.size();)
          {
            end_position += positions_in_cache;
            for(size_t p = 0; p < height; ++p)
              {
                const size_t from = next[p],
                             end = nonzeros.begin[first_p + p + 1];
                while(next[p] < end
                      && size_t(nonzeros.index[next[p]]) < end_position)
                  ++next[p];
                add_sparse_products(
                  basis, int(prime), nonzeros.residues.column(prime) + from,
                  nonzeros.index.data() + from, next[p] - from,
                  group.U_residues.column(prime), num_lanes,
                  sums + num_lanes * p, num_terms[p]);
              }
          }
        reduce_with_cofactor(basis, int(prime), num_lanes * height, sums);
        for(size_t lane = 0; lane < num_lanes; ++lane)
          for(size_t p = 0; p < height; ++p)
            products[p + height * (prime + num_primes * lane)]
              = float(sums[lane + num_lanes * p]);
      }
    Fixed_Float<L> *column = scratch.get<Fixed_Float<L>>(height);
    for(size_t q = std::max(group.first_q, first_p); q < group.end_q; ++q)
      {
        const size_t lane = q - group.first_q,
                     count = std::min(height, q + 1 - first_p);
        sums_from_residues<L>(basis, count,
                              products + height * num_primes * lane, height,
                              group.U_exponents[lane], column);
        for(size_t p = 0; p < count; ++p)
          store(first_p + p, q,
                ldexp(column[p], nonzeros.exponents[first_p + p]));
      }
  }
};
}

template <int L>
int64_t
add_sparse_traces(const std::vector<const std::vector<Sparse_Entry> *> &F,
                  const std::vector<size_t> &order, const size_t capacity,
                  const Scaled_Left_Factor &A,
                  const Array_View<const Fixed_Float<L>> &B,
                  const Array_View<Fixed_Float<L>> &S, const Work_Share share)
{
  if(F.empty())
    return 0;
  const size_t first = S.height - S.width;
  const Sparse_Traces<L> traces(F, capacity, A, B);
  // Only the task that writes S_pp writes loss[p]. Another process may
  // own that pair, in which case its loss enters the maximum there.
  std::vector<int64_t> loss(F.size());
  const auto store
    = [&](const size_t p, const size_t q, const Fixed_Float<L> &trace) {
        if(p == q)
          loss[p] = traces.lost_bits(p, trace);
        const auto [i, j] = std::minmax(order[p], order[q]);
        S(i, j - first) = S(i, j - first) + trace;
      };
  // The last groups have most of the work, so each share has some of them
  const size_t first_q = std::find_if(order.begin(), order.end(),
                                      [&](size_t q) { return q >= first; })
                         - order.begin();
  typename Sparse_Traces<L>::Remaining_Groups remaining{share.index,
                                                        share.count, first_q};
  Task_Group tasks;
  // Two values of q for each thread at the same time keep the threads busy
  const size_t groups_at_a_time = 1 + 2 * num_threads() / num_lanes;
  for(size_t i = 0; i < groups_at_a_time; ++i)
    traces.start_group(tasks, remaining, store);
  tasks.wait();
  return *std::max_element(loss.begin(), loss.end());
}

// CMakeLists.txt compiles this file once for each number of words
template int64_t
add_sparse_traces(const std::vector<const std::vector<Sparse_Entry> *> &,
                  const std::vector<size_t> &, size_t,
                  const Scaled_Left_Factor &,
                  const Array_View<const Fixed_Float<SDPB_WORDS_COMPILED>> &,
                  const Array_View<Fixed_Float<SDPB_WORDS_COMPILED>> &,
                  Work_Share);
}

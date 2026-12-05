#pragma once

#include <limits>

// Blocked Cholesky and triangular solve for El::Matrix<El::BigFloat> whose
// O(n^3) work is done as matrix multiplications on fixed-point integers:
// residues modulo ~100 primes, cblas_dgemm for each prime, and CRT,
// as in bigint_syrk (see bigint_syrk/Readme.md); residues and CRT by BLAS
// (sdpb_util/bigint_shared_memory/fmpz/blas_residues.hxx). See Readme.md.
// Small diagonal blocks are handled in BigFloat.
//
// Precision: in each product C -= A op(B), row i of A and column j of op(B)
// are scaled by powers of 2 so that their largest entries are ~2^bits, with
// bits = El::gmp::Precision() + guard_bits, and rounded to integers.
// The integer product is exact, so the error of C_ij is bounded by
// ~k * 2^-bits * max_l |A_il| * max_l |op(B)_lj|.
// For Cholesky this is the usual normwise backward error bound
// |dA_ij| <~ eps * sqrt(A_ii A_jj).

#include <El.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

struct Timers;

// Test hooks: SDPB_TEST_HOOKS=multimodular_base_size=N and
// multimodular_distributed_min=N override base_size and distributed_min_size,
// so that the
// multimodular kernels run on small test SDPs, whose Schur blocks are below
// the default base_size.
struct Multimodular_Blas_Config;
void apply_multimodular_test_overrides(Multimodular_Blas_Config &config);

// Throws unless the GEMM and Trsm residues and CRT are exact at this
// precision (bits), for any inner dimension up to 2^24: up to 3200 bits
// with the default config. sdpb checks it at startup.
void check_multimodular_precision(const Multimodular_Blas_Config &config,
                                  long precision);
// The same test, without throwing (sdpb runs El's kernels above
// the limit)
bool multimodular_precision_supported(const Multimodular_Blas_Config &config,
                                      long precision);

struct Multimodular_Blas_Config
{
  // Diagonal blocks of at most this size are processed in BigFloat
  // (Cholesky / substitution); also the panel height of the
  // left-looking Trsm
  int base_size = 32;
  // Multimodular_Block_Factor: Cholesky levels of at least this many rows
  // are split over the block's grid
  int distributed_min_size = 256;
  // Extra bits of the fixed-point integers on top of El::gmp::Precision()
  int guard_bits = 64;
  // Columns of op(B) processed at once (bounds the memory for residues)
  int column_chunk = 256;
  // If > 0: the residues of A in C -= A op(B) may use at most this memory;
  // larger A are processed in row blocks (op(B) is then converted once per
  // block)
  size_t gemm_A_bytes = 0;
  // Reconstruct products with FLINT's fmpz_multi_CRT_ui (exact, slower)
  // instead of the truncated BLAS CRT. For testing.
  bool flint_crt = false;
  // Trsm: left-looking (each conversion once) instead of recursive, when
  // B has at most left_looking_max_ratio * L.Height() columns. (Measured:
  // left-looking is faster for few columns, e.g. a 975-row block with 262
  // columns per rank; recursive is faster for many, e.g. 195 x 1834.)
  bool left_looking = true;
  double left_looking_max_ratio = 2.0;
  // Left-looking Trsm: headroom of the per-column fixed-point scale of X
  int growth_bits = 32;
  // Left-looking Trsm: memory for the stored residues of X; sets the
  // number of columns processed at once (L is converted once per chunk)
  size_t left_looking_bytes = size_t(384) << 20;
  // Multimodular_Block_Factor on a shared grid: a failed
  // Cholesky of a base block, computed by the grid's rank 0, is agreed over
  // the grid, so that every rank of the grid throws (and the call ends with
  // a precision fallback request). Otherwise only rank 0 throws.
  bool collective_failure = false;
};

struct Multimodular_Blas_Timings
{
  double base_seconds = 0;     // El::Cholesky / El::Trsm on diagonal blocks
  double to_int_seconds = 0;   // scaling, BigFloat -> fmpz, residues
  double blas_seconds = 0;     // cblas_dgemm over all primes
  double from_int_seconds = 0; // CRT, fmpz -> BigFloat, update of C
  size_t num_gemms = 0;
  size_t max_num_primes = 0;
  size_t num_rescales = 0; // left-looking Trsm: column scale raised
  void add(const Multimodular_Blas_Timings &other);
};

// C -= A * op(B), op(B) = B or B^T.
// If lower_only, only C(i,j) with i >= j are updated
// (the strictly upper triangle of C is left untouched).
void multimodular_gemm_sub(El::Matrix<El::BigFloat> &C,
                           const El::Matrix<El::BigFloat> &A,
                           El::Orientation orientation_B,
                           const El::Matrix<El::BigFloat> &B, bool lower_only,
                           const Multimodular_Blas_Config &config,
                           Multimodular_Blas_Timings &timings);
// Same, but only C(i,j) with i >= row_start[j] are updated.
void multimodular_gemm_sub(El::Matrix<El::BigFloat> &C,
                           const El::Matrix<El::BigFloat> &A,
                           El::Orientation orientation_B,
                           const El::Matrix<El::BigFloat> &B,
                           const std::vector<int> &row_start,
                           const Multimodular_Blas_Config &config,
                           Multimodular_Blas_Timings &timings);

// The same product split in two, so that the
// fixed-point form of a matrix can be made once and read by several ranks
// (multimodular_cholesky_upper_dist's node-shared panel).
//
// multimodular_fixed_columns: the fixed-point form of each column of the
// k x w matrix M at the kernel precision, as multimodular_gemm_sub makes it
// for a row of A (left: its residues times u_p, unless flint_crt) and for a
// column of op(B) (right): exp[j], the binary exponent of column j's largest
// entry (multimodular_no_exponent for a zero column), len[j], one past its
// last nonzero entry, and prime p's residues of column j at
// out + p * prime_stride + j * k (k entries; left or right may be nullptr).
// The residues of an entry depend only on the entry and its column's
// exponent, so they are the ones multimodular_gemm_sub computes.
constexpr long multimodular_no_exponent = std::numeric_limits<long>::min();
// the number of primes of an inner dimension k at the kernel precision
size_t multimodular_num_primes(int k, const Multimodular_Blas_Config &config);
void multimodular_fixed_columns(const El::Matrix<El::BigFloat> &M,
                                const Multimodular_Blas_Config &config,
                                long *exp, int *len, int32_t *left,
                                int32_t *right, size_t prime_stride);
// C -= A B as multimodular_gemm_sub(C, A, NORMAL, B, row_start, row_end),
// from the fixed-point forms: A (m x k) by rows, prime p's m x k residues
// (column-major) at A_res + p * m * k with row_exp (m); B (k x n) by
// columns, prime p's column j at B_res + p * B_prime_stride + j * k, with
// col_exp and col_len (n). Bit for bit multimodular_gemm_sub's C.
void multimodular_gemm_sub_fixed(
  El::Matrix<El::BigFloat> &C, int k, const int32_t *A_res,
  const std::vector<long> &row_exp, const int32_t *B_res,
  size_t B_prime_stride, const std::vector<long> &col_exp,
  const std::vector<int> &col_len, const std::vector<int> &row_start,
  const std::vector<int> &row_end, const Multimodular_Blas_Config &config,
  Multimodular_Blas_Timings &timings);

// B := L^{-1} B, L lower triangular with nonzero diagonal
// (only the lower triangle of L is read).
void multimodular_gemm_sub(El::Matrix<El::BigFloat> &C,
                           const El::Matrix<El::BigFloat> &A,
                           El::Orientation orientation_B,
                           const El::Matrix<El::BigFloat> &B,
                           const std::vector<int> &row_start,
                           const std::vector<int> &row_end,
                           const Multimodular_Blas_Config &config,
                           Multimodular_Blas_Timings &timings);

// Cholesky of a distributed matrix, A = U^T U (upper), as
// El::cholesky::UpperVariant3Blocked, with the trailing update
// A22 -= A12^T A12 by multimodular BLAS.
// block_size <= 0: El::Blocksize(). mm_diag: diagonal blocks by
// multimodular_cholesky_lower instead of El::Cholesky.
// node_mode, bits (the same factor, bit for bit, in every mode):
//   mmq_node_diag (--qCholeskyNodeDiag): each diagonal block is gathered
//     once per node into node-shared memory instead of once per rank;
//   mmq_node_factor (--qCholeskyNodeFactor), with mm_diag: each diagonal
//     block's factorization is shared among the node's ranks.
constexpr int mmq_node_diag = 1, mmq_node_factor = 2;
struct Multimodular_Cholesky_Dist_Timings
{
  double diag = 0, panel = 0, redist = 0, update = 0;
  // parts of diag: the gather of the diagonal block, its factorization
  double diag_gather = 0, diag_factor = 0;
  // parts of redist: A12 to [STAR,MC], to
  // [STAR,MR], and back into A from [STAR,MR]
  double redist_mc = 0, redist_mr = 0, redist_back = 0;
  Multimodular_Blas_Timings mm;
};
void multimodular_cholesky_upper_dist(El::DistMatrix<El::BigFloat> &A,
                                      int block_size, bool mm_diag,
                                      const Multimodular_Blas_Config &config,
                                      Multimodular_Cholesky_Dist_Timings &t,
                                      Timers *timers = nullptr,
                                      int node_mode = 0);
// Estimated workspace per rank, in bytes, of
// multimodular_cholesky_upper_dist for an n x n matrix on a grid of
// grid_height rows: the residues of the trailing update's C (column_chunk
// columns) and A12^T (block_size columns) for the first panel. An estimate
// from the allocations.
size_t multimodular_cholesky_upper_dist_bytes(
  int n, int grid_height, int block_size,
  const Multimodular_Blas_Config &config);

void multimodular_trsm_left_lower(const El::Matrix<El::BigFloat> &L,
                                  El::Matrix<El::BigFloat> &B,
                                  const Multimodular_Blas_Config &config,
                                  Multimodular_Blas_Timings &timings);

// Left-looking variant (see multimodular_gemm.cxx); used by
// multimodular_trsm_left_lower when config.left_looking.
// L_residues (may be nullptr): the residues of L's panels,
// computed once by compute_trsm_L_residues and shared by every call (and
// rank) that solves columns with this L; the result is the same bit for bit.
struct Trsm_L_Residues;
void multimodular_trsm_left_looking(const El::Matrix<El::BigFloat> &L,
                                    El::Matrix<El::BigFloat> &B,
                                    const Multimodular_Blas_Config &config,
                                    Multimodular_Blas_Timings &timings,
                                    const Trsm_L_Residues *L_residues
                                    = nullptr);

// The residues of L as the left-looking Trsm uses them: for each panel of
// base_size rows starting at row r0 > 0, the h x r0 block L(r0..r0+h, 0..r0)
// in fixed point with one scale per row (row_exp), modulo each prime.
// The arrays are caller-owned (e.g. shared memory): row_exp has n entries,
// residues has trsm_L_residues_count(n, config) entries.
struct Trsm_L_Residues
{
  long *row_exp = nullptr;
  int32_t *residues = nullptr;
};
size_t trsm_L_residues_count(int n, const Multimodular_Blas_Config &config);
// Fill the panels number first_panel, first_panel + panel_step, ...
// (panel k starts at row k * base_size), so that several ranks can share
// the work.
void compute_trsm_L_residues(const El::Matrix<El::BigFloat> &L,
                             const Multimodular_Blas_Config &config,
                             int first_panel, int panel_step,
                             const Trsm_L_Residues &out);

// B := L^{-1} B by forward substitution in BigFloat (base case)
void substitution_trsm(const El::Matrix<El::BigFloat> &L,
                       El::Matrix<El::BigFloat> &B);

// Lower Cholesky factor in BigFloat for small A, lower triangle only
void base_cholesky_lower(El::Matrix<El::BigFloat> &A);

// A := L, the lower Cholesky factor of A, as El::Cholesky(LOWER, A):
// only the lower triangle is read and written.
void multimodular_cholesky_lower(El::Matrix<El::BigFloat> &A,
                                 const Multimodular_Blas_Config &config,
                                 Multimodular_Blas_Timings &timings);

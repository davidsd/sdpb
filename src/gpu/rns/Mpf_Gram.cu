// GPU backend for SDPB: Q-formation path on device floats.  See Mpf_Gram.hxx.
// Based on SDPviBe by Antoine Tilloy (https://github.com/AntoineTilloy/SDPviBe),
// the prototype of this backend: the float format, the column alignment and the
// rounding back to floats follow sdpvibe/mpf.py (MPF, normalize, GramAcc) and
// sdpvibe/limbops.py (shift_round).  Portions adapted from SDPviBe, Copyright
// (c) 2026 Antoine Tilloy, MIT License (docs/GPU_backend_credits.md).

#include "Mpf_Gram.hxx"
#include "Limb_Sizes.hxx"
#include "rns_kernels.cuh"

#include <climits>
#include <cmath>
#include <vector>
#include <sstream>
#include <stdexcept>

#define MG_CHECK(x)                                                           \
  do                                                                          \
    {                                                                         \
      cudaError_t e_ = (x);                                                   \
      if(e_ != cudaSuccess)                                                   \
        {                                                                     \
          std::ostringstream ss_;                                             \
          ss_ << __FILE__ << ":" << __LINE__ << ": " << cudaGetErrorString(e_); \
          throw std::runtime_error(ss_.str());                                \
        }                                                                     \
  } while(0)

namespace sdpb_gpu
{
  namespace
  {
    constexpr int threads = 256;
    constexpr int LMAX = 64; // limbs per float handled by the kernels

    int64_t nblocks(int64_t n) { return (n + threads - 1) / threads; }

    // bit length of |x| for an L-limb two's complement x (|x| = 2^k for
    // negatives may read one less; callers add a guard bit)
    __device__ int bitlen_tc(const int32_t *m, int64_t plane, int64_t idx,
                             int L)
    {
      uint32_t ext = m[(int64_t)(L - 1) * plane + idx] < 0 ? 0xffffffffu : 0u;
      for(int t = L - 1; t >= 0; --t)
        {
          uint32_t w = uint32_t(m[(int64_t)t * plane + idx]) ^ ext;
          if(w)
            return 32 * t + 32 - __clz(w);
        }
      return 0;
    }

    // column maxima of e + bitlen(m) (+1 guard bit): one thread block per
    // (column, slice of rows), a block reduction, then one atomicMax
    __global__ void col_tops(const int32_t *__restrict__ m,
                             const int64_t *__restrict__ e, int L,
                             int64_t rows, int64_t cols, int64_t pl,
                             unsigned long long *top, int64_t in_bstride = 0,
                             int64_t top_bstride = 0, int64_t in_ld = 0)
    {
      // batch b = blockIdx.z: block b's matrix at offset b*in_bstride, its
      // column maxima at top + b*top_bstride
      m += blockIdx.z * in_bstride;
      e += blockIdx.z * in_bstride;
      top += blockIdx.z * top_bstride;
      const int64_t j = blockIdx.x;
      const int64_t r0 = int64_t(blockIdx.y) * blockDim.x * 16;
      long long best = LLONG_MIN;
      for(int64_t i = r0 + threadIdx.x; i < rows && i < r0 + blockDim.x * 16;
          i += blockDim.x)
        {
          const int64_t idx = j * (in_ld ? in_ld : rows) + i;
          const int64_t ex = e[idx];
          if(ex == MPF_EZ)
            continue;
          int bl = bitlen_tc(m, pl, idx, L);
          if(bl)
            best = max(best, (long long)(ex + bl + 1));
        }
      __shared__ long long red[256];
      red[threadIdx.x] = best;
      __syncthreads();
      for(int w = blockDim.x / 2; w > 0; w /= 2)
        {
          if(threadIdx.x < w)
            red[threadIdx.x] = max(red[threadIdx.x], red[threadIdx.x + w]);
          __syncthreads();
        }
      if(threadIdx.x == 0 && red[0] != LLONG_MIN)
        atomicMax(top + j, (unsigned long long)(red[0]) ^ 0x8000000000000000ULL);
    }

    // col_tops and make_refs in one kernel, when one thread block holds a whole
    // column (rows <= 16 * 256), so that a product launches one kernel per
    // operand instead of a memset and two kernels (on Q most products are
    // small and these launches are a large part of their time)
    __global__ void col_refs(const int32_t *__restrict__ m,
                             const int64_t *__restrict__ e, int L, int64_t rows,
                             int64_t pl, int D, int64_t *__restrict__ Eref,
                             int64_t in_bstride, int64_t ref_bstride, int64_t ld)
    {
      m += blockIdx.y * in_bstride;
      e += blockIdx.y * in_bstride;
      const int64_t j = blockIdx.x;
      long long best = LLONG_MIN;
      for(int64_t i = threadIdx.x; i < rows; i += blockDim.x)
        {
          const int64_t idx = j * ld + i;
          const int64_t ex = e[idx];
          if(ex == MPF_EZ)
            continue;
          const int bl = bitlen_tc(m, pl, idx, L);
          if(bl)
            best = max(best, (long long)(ex + bl + 1));
        }
      __shared__ long long red[256];
      red[threadIdx.x] = best;
      __syncthreads();
      for(int w = blockDim.x / 2; w > 0; w /= 2)
        {
          if(threadIdx.x < w)
            red[threadIdx.x] = max(red[threadIdx.x], red[threadIdx.x + w]);
          __syncthreads();
        }
      if(threadIdx.x == 0)
        (Eref + blockIdx.y * ref_bstride)[j]
          = red[0] <= MPF_EZ / 2 ? 0 : red[0] - 8LL * D + 1;
    }

    __global__ void make_refs(const unsigned long long *top, int64_t *Eref,
                              int64_t cols, int D)
    {
      int64_t j = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(j >= cols)
        return;
      long long t = (long long)(top[j] ^ 0x8000000000000000ULL);
      Eref[j] = t <= MPF_EZ / 2 ? 0 : t - 8LL * D + 1;
    }

    // Residues of A = round_half_up(m 2^(e - Eref_j)) (|A| < 2^(8D-2)) modulo
    // gc primes, straight from the float's limbs, all in registers:
    //   w = m sign-extended to L+1 limbs (+ 2^(s-1) if s >= 1), shifted right by
    //   s = 32 qs + rs bits with a barrel shifter over limbs (static indices,
    //   predicated) and funnel shifts, giving A as WA = L+2 two's complement
    //   limbs; then res(A) = sum_k a_k c_k - neg c_WA (mod m), c_k = 2^(32k)
    //   mod m from shared memory with the same index in every lane (broadcast).
    // Centred, r = 128 h + l, s = h + l, written to R[(X*gc + p)*plane +
    // j*ld + i]; rows i >= rows are zero.
    template <int LT, int WT = (LT > 0 ? LT + 2 : 0)>
    __global__ void mpf_residues(const int32_t *__restrict__ m,
                                 const int64_t *__restrict__ e, int Lrt,
                                 int64_t rows, int64_t cols, int64_t ld,
                                 int64_t pl, int64_t r_off,
                                 const int64_t *__restrict__ Eref,
                                 const uint32_t *__restrict__ ctab,
                                 const uint32_t *__restrict__ unused,
                                 const int32_t *__restrict__ primes,
                                 const double *__restrict__ minv, int gc,
                                 int8_t *__restrict__ R, int64_t plane,
                                 int64_t in_bstride = 0, int64_t eref_bstride = 0,
                                 int64_t r_bstride = 0,
                                 const int32_t *__restrict__ colmap = nullptr,
                                 int64_t win0 = 0, int64_t win = 0,
                                 int64_t in_ld = 0, bool local_refs = false,
                                 const int32_t *__restrict__ rowmap = nullptr)
    {
      // rowmap: row i of the output is row rowmap[i] of the input
      // colmap: column j of the output is column colmap[j] of the input
      // (Eref too). win > 0: only rows win0..win0+win-1 are written
      // batch b = blockIdx.y: input at offset b*in_bstride, column exponents
      // at Eref + b*eref_bstride, output at r_off + b*r_bstride
      m += blockIdx.y * in_bstride;
      e += blockIdx.y * in_bstride;
      Eref += blockIdx.y * eref_bstride;
      r_off += blockIdx.y * r_bstride;
      const int L = LT > 0 ? LT : Lrt;
      constexpr int XN = LT > 0 ? LT + 3 : LMAX + 3; // working limbs
      // WA words of the aligned integer: L + 2 always, or WT if the digits
      // allow (|A| < 2^(8 digits - 2 + 1), so 8 digits <= 32 WT is enough)
      const int CK = L + 3, WA = WT > 0 ? WT : L + 2;
      extern __shared__ uint32_t sc[]; // [gc][CK]
      for(int q = threadIdx.x; q < gc * CK; q += blockDim.x)
        sc[q] = ctab[q];
      __syncthreads();
      const int64_t wn = win ? win : ld;
      const int64_t q64 = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(q64 >= wn * cols)
        return;
      // one block's entries: below 2^32
      const uint32_t q = uint32_t(q64), uw = uint32_t(wn), j32 = q / uw;
      const int64_t j = j32, i = win0 + (q - j32 * uw), idx = j * ld + i;
      const int64_t jm = colmap ? colmap[j] : j;
      uint32_t x[XN];
      bool zero = true;
      uint32_t ext = 0;
      if(i < rows && jm >= 0)
        {
          const int64_t in = jm * (in_ld ? in_ld : rows) + (rowmap ? rowmap[i] : i);
          const int64_t ex = e[in];
          const long long s = (ex == MPF_EZ) ? (1LL << 40)
            : (long long)(Eref[local_refs ? j : jm] - ex);
          if(s <= 32LL * L + 1 && s >= -32LL)
            {
              zero = false;
              // x = [0, w_0, ..., w_L] (one limb up, so that s >= -32 is a right shift)
#pragma unroll
              for(int t = 0; t < XN; ++t)
                x[t] = (t >= 1 && t <= L) ? uint32_t(m[(int64_t)(t - 1) * pl + in]) : 0u;
              ext = int32_t(x[L]) < 0 ? 0xffffffffu : 0u;
#pragma unroll
              for(int t = 0; t < XN; ++t)
                if(t >= L + 1)
                  x[t] = ext;
              // rounding: + 2^(s-1) at bit s - 1 + 32 of x
              if(s >= 1)
                {
                  const int qr = int((s + 31) >> 5), rr = int((s + 31) & 31);
                  unsigned long long c = 0;
#pragma unroll
                  for(int t = 0; t < XN; ++t)
                    {
                      unsigned long long add = (t == qr) ? (1ULL << rr) : 0ULL;
                      unsigned long long v = (unsigned long long)x[t] + add + c;
                      x[t] = uint32_t(v);
                      c = v >> 32;
                    }
                }
              ext = int32_t(x[XN - 1]) < 0 ? 0xffffffffu : 0u;
              // right shift by s + 32 = 32 u + rs bits, u in [0, L+1]
              const int u = int((s + 32) >> 5), rs = int((s + 32) & 31);
#pragma unroll
              for(int b = 0; b < 7; ++b)
                {
                  const int st = 1 << b;
                  if(st < XN && (u & st))
                    {
#pragma unroll
                      for(int t = 0; t < XN; ++t)
                        x[t] = (t + st < XN) ? x[t + st] : ext;
                    }
                }
#pragma unroll
              for(int t = 0; t < XN; ++t)
                if(t < WA)
                  x[t] = __funnelshift_r(x[t], (t + 1 < XN) ? x[t + 1] : ext, rs);
            }
        }
      const bool neg = int32_t(x[WA - 1]) < 0 && !zero;
      int8_t *rh = R + r_off + idx, *rl = rh + int64_t(gc) * plane,
             *rs = rl + int64_t(gc) * plane;
      for(int p = 0; p < gc; ++p)
        {
          int8_t hi8 = 0, lo8 = 0;
          if(!zero)
            {
              const int32_t mp = primes[p];
              const uint32_t *c = sc + p * CK;
              unsigned long long acc = neg ? (unsigned long long)(mp - c[WA]) : 0ULL;
              // a 32 x 32 multiply-add: as a 64-bit multiplication the compiler
              // keeps a (zero) high word of every x[t] in a register
#pragma unroll
              for(int t = 0; t < XN; ++t)
                if(t < WA)
                  {
                    const uint32_t ct = c[t];
                    asm("mad.wide.u32 %0, %1, %2, %0;"
                        : "+l"(acc)
                        : "r"(x[t]), "r"(ct));
                  }
              int32_t r = rns_detail::mod_low((long long)acc, mp, minv[p]);
              r = r > mp / 2 ? r - mp : r;
              const int32_t lo = ((r + 64) & 127) - 64;
              hi8 = (int8_t)((r - lo) >> 7);
              lo8 = (int8_t)lo;
            }
          *rh = hi8;
          *rl = lo8;
          *rs = (int8_t)(hi8 + lo8);
          rh += plane;
          rl += plane;
          rs += plane;
        }
    }

    // exact packed Q (W limb planes) * 2^(Eref_i + Eref_j) -> floats with
    // |m| of exactly 32L-2 bits (round half away from zero)
    __global__ void normalize_packed(const int32_t *__restrict__ Qi, int W,
                                     int64_t total, int64_t N,
                                     const int64_t *__restrict__ Eref, int L,
                                     int32_t *__restrict__ om,
                                     int64_t *__restrict__ oe)
    {
      int64_t e = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(e >= total)
        return;
      // column j of packed entry e: j N - j(j-1)/2 <= e
      double b = 2.0 * N + 1.0;
      int64_t j = (int64_t)floor((b - sqrt(b * b - 8.0 * double(e))) / 2.0);
      auto off = [&](int64_t c) { return c * N - c * (c - 1) / 2; };
      while(j > 0 && off(j) > e)
        --j;
      while(off(j + 1) <= e)
        ++j;
      const int64_t i = j + (e - off(j));
      constexpr int WMAX = 96;
      uint32_t a[WMAX];
      for(int t = 0; t < W; ++t)
        a[t] = uint32_t(Qi[(int64_t)t * total + e]);
      const bool neg = int32_t(a[W - 1]) < 0;
      if(neg)
        {
          unsigned long long c = 1;
          for(int t = 0; t < W; ++t)
            {
              unsigned long long v = (unsigned long long)(~a[t]) + c;
              a[t] = uint32_t(v);
              c = v >> 32;
            }
        }
      int bl = 0;
      for(int t = W - 1; t >= 0; --t)
        if(a[t])
          {
            bl = 32 * t + 32 - __clz(a[t]);
            break;
          }
      if(bl == 0)
        {
          for(int t = 0; t < L; ++t)
            om[(int64_t)t * total + e] = 0;
          oe[e] = MPF_EZ;
          return;
        }
      const int NB = 32 * L - 2;
      int sh = bl - NB;
      uint32_t r[LMAX + 1];
      for(int pass = 0; pass < 2; ++pass)
        {
          // r = round_half_up(a / 2^sh) on the magnitude (sh may be < 0)
          for(int t = 0; t <= L; ++t)
            {
              long long bit = 32LL * t + sh;
              long long q = bit >> 5;
              int rr = int(bit - (q << 5));
              uint32_t lo = (q >= 0 && q < W) ? a[q] : 0u;
              uint32_t hi = (q + 1 >= 0 && q + 1 < W) ? a[q + 1] : 0u;
              r[t] = uint32_t((((unsigned long long)hi << 32) | lo) >> rr);
            }
          if(sh >= 1)
            {
              long long bit = sh - 1;
              uint32_t g = (bit >> 5) < W ? (a[bit >> 5] >> (bit & 31)) & 1u : 0u;
              unsigned long long c = g;
              for(int t = 0; t <= L && c; ++t)
                {
                  unsigned long long v = (unsigned long long)r[t] + c;
                  r[t] = uint32_t(v);
                  c = v >> 32;
                }
            }
          // renormalize once if rounding carried into bit NB
          if((r[L - 1] >> (NB - 32 * (L - 1))) == 0 && r[L] == 0)
            break;
          ++sh;
        }
      if(neg)
        {
          unsigned long long c = 1;
          for(int t = 0; t < L; ++t)
            {
              unsigned long long v = (unsigned long long)(~r[t]) + c;
              r[t] = uint32_t(v);
              c = v >> 32;
            }
        }
      for(int t = 0; t < L; ++t)
        om[(int64_t)t * total + e] = int32_t(r[t]);
      oe[e] = Eref[i] + Eref[j] + sh;
    }
    // exact block products (W limb planes over batch*mp*n, column-major per
    // block, leading dimension mp) times 2^(EA_i + EB_j) -> floats (batch, m x n)
    // panel version: columns j0..j0+pc-1, exact input (b, jj, i) at
    // b*mp*pc + jj*mp + i of in_plane entries; output (batch, m x n) floats
    // one entry of normalize_blocks: exact limbs Ci[t*in_plane + ei] (W) times
    // 2^ebase -> float om[t*total + eo], oe[eo]
    __device__ __noinline__ void round_entry(const int32_t *__restrict__ Ci,
                                             int W, int64_t in_plane,
                                             int64_t ei, int L, int64_t total,
                                             int64_t eo, int64_t ebase,
                                             int32_t *__restrict__ om,
                                             int64_t *__restrict__ oe,
                                             bool negate = false)
    {
      constexpr int WMAX = 96;
      uint32_t a[WMAX];
      for(int t = 0; t < W; ++t)
        a[t] = uint32_t(Ci[(int64_t)t * in_plane + ei]);
      const bool magn_neg = int32_t(a[W - 1]) < 0, neg = magn_neg != negate;
      if(magn_neg)
        {
          unsigned long long c = 1;
          for(int t = 0; t < W; ++t)
            {
              unsigned long long v = (unsigned long long)(~a[t]) + c;
              a[t] = uint32_t(v);
              c = v >> 32;
            }
        }
      int bl = 0;
      for(int t = W - 1; t >= 0; --t)
        if(a[t])
          {
            bl = 32 * t + 32 - __clz(a[t]);
            break;
          }
      if(bl == 0)
        {
          for(int t = 0; t < L; ++t)
            om[(int64_t)t * total + eo] = 0;
          oe[eo] = MPF_EZ;
          return;
        }
      const int NB = 32 * L - 2;
      int sh = bl - NB;
      uint32_t r[LMAX + 1];
      for(int pass = 0; pass < 2; ++pass)
        {
          for(int t = 0; t <= L; ++t)
            {
              long long bit = 32LL * t + sh;
              long long q = bit >> 5;
              int rr = int(bit - (q << 5));
              uint32_t lo = (q >= 0 && q < W) ? a[q] : 0u;
              uint32_t hi = (q + 1 >= 0 && q + 1 < W) ? a[q + 1] : 0u;
              r[t] = uint32_t((((unsigned long long)hi << 32) | lo) >> rr);
            }
          if(sh >= 1)
            {
              long long bit = sh - 1;
              uint32_t g = (bit >> 5) < W ? (a[bit >> 5] >> (bit & 31)) & 1u : 0u;
              unsigned long long c = g;
              for(int t = 0; t <= L && c; ++t)
                {
                  unsigned long long v = (unsigned long long)r[t] + c;
                  r[t] = uint32_t(v);
                  c = v >> 32;
                }
            }
          if((r[L - 1] >> (NB - 32 * (L - 1))) == 0 && r[L] == 0)
            break;
          ++sh;
        }
      if(neg)
        {
          unsigned long long c = 1;
          for(int t = 0; t < L; ++t)
            {
              unsigned long long v = (unsigned long long)(~r[t]) + c;
              r[t] = uint32_t(v);
              c = v >> 32;
            }
        }
      for(int t = 0; t < L; ++t)
        om[(int64_t)t * total + eo] = int32_t(r[t]);
      oe[eo] = ebase + sh;
    }

    // every option of normalize_blocks_reg, for any L and W: the general path
    __global__ void normalize_blocks(const int32_t *__restrict__ Ci, int W,
                                     int64_t in_plane, int64_t mp, int64_t m,
                                     int64_t n, int64_t total,
                                     const int64_t *__restrict__ EA,
                                     const int64_t *__restrict__ EB, int L,
                                     int32_t *__restrict__ om,
                                     int64_t *__restrict__ oe, int64_t j0,
                                     int64_t pc, int64_t row0, bool negate,
                                     const int32_t *__restrict__ colmap = nullptr,
                                     int exp_shift = 0, bool flat = false,
                                     int64_t out_plane = 0, int64_t out_bs = 0,
                                     int64_t out_ld = 0)
    {
      const int64_t q = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      const int64_t batch = total / (m * n), mr = m - row0, mrp = mp - row0;
      if(q >= batch * mr * pc)
        return;
      const int64_t b = q / (mr * pc), rem = q % (mr * pc);
      const int64_t jj = rem / mr, ir = rem % mr, i = ir + row0;
      const int64_t j = colmap ? colmap[j0 + jj] : j0 + jj;
      round_entry(Ci, W, in_plane, b * mrp * pc + jj * mrp + ir, L,
                  out_plane ? out_plane : total,
                  flat ? j * batch * m + b * m + i
                       : b * (out_bs ? out_bs : m * n)
                           + j * (out_ld ? out_ld : m) + i,
                  EA[b * m + i] + EB[b * n + j] + exp_shift, om, oe, negate);
    }

    // the same rounding with the limbs in registers: static indices, a
    // barrel shifter over limbs and funnel shifts instead of local arrays
    // with data-dependent indices; the rare cases (fewer bits than a float
    // holds, or a rounding carry into the top bit) take round_entry
    template <int WM, int LT>
    __global__ void normalize_blocks_reg(const int32_t *__restrict__ Ci, int W,
                                         int64_t in_plane, int64_t mp, int64_t m,
                                         int64_t n, int64_t total,
                                         const int64_t *__restrict__ EA,
                                         const int64_t *__restrict__ EB,
                                         int32_t *__restrict__ om,
                                         int64_t *__restrict__ oe, int64_t j0,
                                         int64_t pc, int64_t row0, bool negate,
                                         const int32_t *__restrict__ colmap = nullptr,
                                         int exp_shift = 0, bool flat = false,
                                         int64_t out_plane = 0, int64_t out_bs = 0,
                                         int64_t out_ld = 0)
    {
      // rows row0..m-1 of the panel (Product_Lower_Only: row0 = j0)
      const int64_t q = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      const int64_t batch = total / (m * n), mr = m - row0, mrp = mp - row0;
      if(q >= batch * mr * pc)
        return;
      const int64_t b = q / (mr * pc), rem = q % (mr * pc);
      const int64_t jj = rem / mr, ir = rem % mr, i = ir + row0;
      const int64_t j = colmap ? colmap[j0 + jj] : j0 + jj;
      const int64_t ei = b * mrp * pc + jj * mrp + ir;
      const int64_t eo = flat ? j * batch * m + b * m + i
                              : b * (out_bs ? out_bs : m * n)
                                  + j * (out_ld ? out_ld : m) + i;
      const int64_t oplane = out_plane ? out_plane : total;
      const int64_t ebase = EA[b * m + i] + EB[b * n + j] + exp_shift;
      uint32_t a[WM];
#pragma unroll
      for(int t = 0; t < WM; ++t)
        a[t] = t < W ? uint32_t(Ci[(int64_t)t * in_plane + ei]) : 0u;
      const bool magn_neg = int32_t(Ci[(int64_t)(W - 1) * in_plane + ei]) < 0;
      const bool neg = magn_neg != negate;
      if(magn_neg)
        {
          unsigned long long c = 1;
#pragma unroll
          for(int t = 0; t < WM; ++t)
            if(t < W)
              {
                const unsigned long long v = (unsigned long long)(~a[t]) + c;
                a[t] = uint32_t(v);
                c = v >> 32;
              }
        }
      int bl = 0;
#pragma unroll
      for(int t = 0; t < WM; ++t)
        if(a[t])
          bl = 32 * t + 32 - __clz(a[t]);
      if(bl == 0)
        {
#pragma unroll
          for(int t = 0; t < LT; ++t)
            om[(int64_t)t * oplane + eo] = 0;
          oe[eo] = MPF_EZ;
          return;
        }
      constexpr int NB = 32 * LT - 2;
      const int sh = bl - NB;
      if(sh < 1)
        {
          // fewer bits than a float holds: an exact shift to the left (common
          // when the low digits of the product are not formed)
          const int ls = -sh, ql = ls >> 5, rl = ls & 31;
          uint32_t r[LT];
#pragma unroll
          for(int t = 0; t < LT; ++t)
            r[t] = a[t];
#pragma unroll
          for(int bb = 0; (1 << bb) < LT; ++bb)
            if(ql & (1 << bb))
              {
#pragma unroll
                for(int t = LT - 1; t >= 0; --t)
                  r[t] = (t >= (1 << bb)) ? r[t - (1 << bb)] : 0u;
              }
          if(rl)
            {
#pragma unroll
              for(int t = LT - 1; t >= 0; --t)
                r[t] = (r[t] << rl) | ((t > 0) ? r[t - 1] >> (32 - rl) : 0u);
            }
          if(neg)
            {
              unsigned long long cc = 1;
#pragma unroll
              for(int t = 0; t < LT; ++t)
                {
                  const unsigned long long v = (unsigned long long)(~r[t]) + cc;
                  r[t] = uint32_t(v);
                  cc = v >> 32;
                }
            }
#pragma unroll
          for(int t = 0; t < LT; ++t)
            om[(int64_t)t * oplane + eo] = int32_t(r[t]);
          oe[eo] = ebase + sh;
          return;
        }
      // the rounding bit, bit sh - 1
      const int gq = (sh - 1) >> 5, gr = (sh - 1) & 31;
      uint32_t g = 0;
#pragma unroll
      for(int t = 0; t < WM; ++t)
        if(t == gq)
          g = (a[t] >> gr) & 1u;
      // a >>= sh: whole limbs by a barrel shifter, then the bits
      const int qs = sh >> 5, rr = sh & 31;
#pragma unroll
      for(int bb = 0; (1 << bb) < WM; ++bb)
        if(qs & (1 << bb))
          {
#pragma unroll
            for(int t = 0; t < WM; ++t)
              a[t] = (t + (1 << bb) < WM) ? a[t + (1 << bb)] : 0u;
          }
      uint32_t r[LT + 1];
#pragma unroll
      for(int t = 0; t <= LT; ++t)
        r[t] = __funnelshift_r(a[t], (t + 1 < WM) ? a[t + 1] : 0u, rr);
      unsigned long long c = g;
#pragma unroll
      for(int t = 0; t <= LT; ++t)
        {
          const unsigned long long v = (unsigned long long)r[t] + c;
          r[t] = uint32_t(v);
          c = v >> 32;
        }
      if((r[LT - 1] >> (NB - 32 * (LT - 1))) != 0 || r[LT] != 0)
        {
          round_entry(Ci, W, in_plane, ei, LT, oplane, eo, ebase, om, oe, negate);
          return;
        }
      if(neg)
        {
          unsigned long long cc = 1;
#pragma unroll
          for(int t = 0; t < LT; ++t)
            {
              const unsigned long long v = (unsigned long long)(~r[t]) + cc;
              r[t] = uint32_t(v);
              cc = v >> 32;
            }
        }
#pragma unroll
      for(int t = 0; t < LT; ++t)
        om[(int64_t)t * oplane + eo] = int32_t(r[t]);
      oe[eo] = ebase + sh;
    }
    __global__ void select_tops(const uint64_t *global_tops,
                                const int32_t *map, uint64_t *local, int n)
    {
      const int j = blockIdx.x * blockDim.x + threadIdx.x;
      if(j < n) local[j] = map[j] >= 0 ? global_tops[map[j]] : 0;
    }

    // add_structured: per row of P (rows x cols exponents, columns ld apart), the
    // number of nonzero entries and two hashes of their columns
    __global__ void row_pattern(const int64_t *__restrict__ e, int64_t rows,
                                int64_t cols, int64_t ld,
                                int32_t *__restrict__ nnz,
                                unsigned long long *__restrict__ h1,
                                unsigned long long *__restrict__ h2)
    {
      const int64_t r = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      if(r >= rows)
        return;
      int32_t c = 0;
      unsigned long long a = 1469598103934665603ULL, b = 0x9e3779b97f4a7c15ULL;
      for(int64_t j = 0; j < cols; ++j)
        if(e[j * ld + r] != MPF_EZ)
          {
            ++c;
            a = (a ^ (unsigned long long)j) * 1099511628211ULL;
            b = (b + (unsigned long long)j + 1) * 0xff51afd7ed558ccdULL;
            b ^= b >> 29;
          }
      nnz[r] = c;
      h1[r] = a;
      h2[r] = b;
    }
    // the nonzero columns of one row, as a byte mask
    __global__ void row_mask(const int64_t *__restrict__ e, int64_t row,
                             int64_t cols, int64_t ld, uint8_t *__restrict__ mask)
    {
      const int64_t j = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      if(j < cols)
        mask[j] = e[j * ld + row] != MPF_EZ;
    }
    // the check: nonzero entries of the listed rows outside the masked columns
    __global__ void rows_outside_mask(const int64_t *__restrict__ e,
                                      const int32_t *__restrict__ rowlist,
                                      int64_t nrows, int64_t cols, int64_t ld,
                                      const uint8_t *__restrict__ mask,
                                      unsigned long long *__restrict__ bad)
    {
      const int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      if(q >= nrows)
        return;
      const int64_t r = rowlist[q];
      unsigned long long c = 0;
      for(int64_t j = 0; j < cols; ++j)
        if(!mask[j] && e[j * ld + r] != MPF_EZ)
          ++c;
      if(c)
        atomicAdd(bad, c);
    }

    __global__ void normalize_rect(const int32_t *in, int W, int nr, int nc,
                                   const int64_t *refs, int L,
                                   int32_t *out, int64_t *exps)
    {
      const int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      const int64_t total = int64_t(nr) * nc;
      if(q < total)
        round_entry(in, W, total, q, L, total, q,
                    refs[nc + q % nr] + refs[q / nr], out, exps);
    }
  }

  void mpf_scan_column_tops(const Mpf_Matrix &P, uint64_t *tops,
                            cudaStream_t stream)
  {
    if(P.rows == 0) return;
    col_tops<<<dim3(unsigned(P.cols), unsigned((P.rows + 4095) / 4096)), 256,
               0, stream>>>(P.m, P.e, P.L, P.rows, P.cols,
                            P.plane ? P.plane : P.rows * P.cols,
                            reinterpret_cast<unsigned long long *>(tops),
                            0, 0, P.ld);
    MG_CHECK(cudaGetLastError());
  }

// One residue launch: the kernel compiled for L_ (with WT = L_ if narrow), or
// the general one. In scope: narrow, grid, sm.
#define MG_RES_CASE(LT, ...)                                                  \
  case LT:                                                                    \
    if(narrow)                                                                \
      mpf_residues<LT, LT><<<grid, threads, sm, stream_>>>(__VA_ARGS__);      \
    else                                                                      \
      mpf_residues<LT><<<grid, threads, sm, stream_>>>(__VA_ARGS__);          \
    break;
#define MG_RESIDUES(...)                                                      \
  switch(L_)                                                                  \
    {                                                                         \
      SDPB_GPU_EACH_L(MG_RES_CASE, __VA_ARGS__)                               \
    default:                                                                  \
      mpf_residues<0><<<grid, threads, sm, stream_>>>(__VA_ARGS__);           \
    }

// One rounding launch for a product of W limbs, with the limbs in registers.
// The caller has checked that a kernel is compiled for L_ and W; otherwise it
// launches normalize_blocks, which gives the same bits. In scope: W, cplane.
#define MG_ROUND_CASE(LT, ...)                                                \
  case LT:                                                                    \
    if(W <= rounding_regs_narrow(LT))                                         \
      normalize_blocks_reg<rounding_regs_narrow(LT), LT>                      \
        <<<nblocks(cplane), threads, 0, stream_>>>(__VA_ARGS__);             \
    else if(W <= 64)                                                          \
      normalize_blocks_reg<64, LT>                                            \
        <<<nblocks(cplane), threads, 0, stream_>>>(__VA_ARGS__);             \
    else                                                                      \
      normalize_blocks_reg<rounding_regs_wide(LT), LT>                        \
        <<<nblocks(cplane), threads, 0, stream_>>>(__VA_ARGS__);             \
    break;
#define MG_ROUND_REG(...)                                                     \
  switch(L_)                                                                  \
    {                                                                         \
      SDPB_GPU_EACH_L(MG_ROUND_CASE, __VA_ARGS__)                             \
    default:                                                                  \
      throw std::logic_error("Mpf_Gemm: rounding kernel");                    \
    }

  Mpf_Gram::Mpf_Gram(int N, int L, int digits, int64_t rows_total,
                     Gram_Options options, cudaStream_t stream)
      : N_(N), L_(L), D_(digits),
        G_(N, digits, rows_total + 16 * 4096, options, stream),
        stream_(stream), timing_(options.timing)
  {
    tile_rows_ = options.tile_rows;
    tile_cols_ = options.tile_cols;
    // (the constructor of G_ received rows_total + 16 * 4096: each chunk's
    // rows are padded to a multiple of 16)
    if(L > LMAX)
      throw std::invalid_argument("Mpf_Gram: too many limbs");
    // the column maximum is shifted by at most 32 bits to the left
    // (s = e_ref - e >= 32L + 2 - 8 digits >= -32)
    if(8 * digits > 32 * L + 34)
      throw std::invalid_argument("Mpf_Gram: digits > (32 L + 34) / 8");
    if(G_.limbs_out() > 96)
      throw std::invalid_argument("Mpf_Gram: too many output limbs");
    // residue tables: c[k] = 2^(32k) mod m_i (k = 0..L+2), inv2[r] = 2^-r mod m_i
    W_ = L + 3;
    const auto &pr = G_.basis().primes;
    std::vector<uint32_t> ct(pr.size() * W_), cp(pr.size() * 32);
    for(size_t q = 0; q < pr.size(); ++q)
      {
        unsigned long long v = 1, m = pr[q], h = (m + 1) / 2, x = 1;
        for(int w = 0; w < W_; ++w)
          {
            ct[q * W_ + w] = uint32_t(v);
            v = (v << 32) % m;
          }
        for(int r = 0; r < 32; ++r)
          {
            cp[q * 32 + r] = uint32_t(x);
            x = x * h % m; // h = 2^-1 mod m (m odd)
          }
      }
    MG_CHECK(cudaMalloc(&d_ctab_, ct.size() * 4));
    MG_CHECK(cudaMalloc(&d_ctop_, cp.size() * 4));
    MG_CHECK(cudaMemcpy(d_ctab_, ct.data(), ct.size() * 4, cudaMemcpyHostToDevice));
    MG_CHECK(cudaMemcpy(d_ctop_, cp.data(), cp.size() * 4, cudaMemcpyHostToDevice));
    MG_CHECK(cudaMalloc(&d_top_, N * sizeof(int64_t)));
    MG_CHECK(cudaMalloc(&d_Eref_, N * sizeof(int64_t)));
    MG_CHECK(cudaMemsetAsync(d_top_, 0, N * sizeof(int64_t), stream_));
    // d_Qint_ (the exact Q) is allocated by the first finish(): an accumulator
    // that only exports residues never needs it
    MG_CHECK(cudaEventCreate(&ev0_));
    MG_CHECK(cudaEventCreate(&ev1_));
  }

  Mpf_Gram::~Mpf_Gram()
  {
    cudaFree(d_top_);
    cudaFree(d_Eref_);
    cudaFree(d_ctab_);
    cudaFree(d_ctop_);
    cudaFree(d_Qint_);
    cudaEventDestroy(ev0_);
    cudaEventDestroy(ev1_);
  }

  void Mpf_Gram::tic()
  {
    if(timing_)
      MG_CHECK(cudaEventRecord(ev0_, stream_));
  }

  void Mpf_Gram::toc(const std::string &phase)
  {
    if(!timing_)
      return;
    MG_CHECK(cudaEventRecord(ev1_, stream_));
    MG_CHECK(cudaEventSynchronize(ev1_));
    float ms = 0;
    MG_CHECK(cudaEventElapsedTime(&ms, ev0_, ev1_));
    ms_[phase] += ms;
  }

  void Mpf_Gram::scan(const Mpf_Matrix &P)
  {
    if(P.cols != N_ || P.L != L_)
      throw std::invalid_argument("Mpf_Gram::scan: shape");
    tic();
    col_tops<<<dim3(unsigned(P.cols), unsigned((P.rows + 4095) / 4096)), 256,
               0, stream_>>>(
      P.m, P.e, L_, P.rows, P.cols, P.rows * P.cols,
      reinterpret_cast<unsigned long long *>(d_top_));
    MG_CHECK(cudaGetLastError());
    refs_ready_ = false;
    toc("column maxima");
  }

  void Mpf_Gram::add(const Mpf_Matrix &P)
  {
    if(P.cols != N_ || P.L != L_)
      throw std::invalid_argument("Mpf_Gram::add: shape");
    add_columns(P, nullptr);
  }

  void Mpf_Gram::set_column_tops(const uint64_t *global_tops, const int32_t *map)
  {
    select_tops<<<nblocks(N_), threads, 0, stream_>>>(
      global_tops, map, reinterpret_cast<uint64_t *>(d_top_), N_);
    MG_CHECK(cudaGetLastError());
    refs_ready_ = false;
  }

  void Mpf_Gram::add_columns(const Mpf_Matrix &P, const int32_t *map)
  {
    if(P.L != L_ || (!map && P.cols != N_))
      throw std::invalid_argument("Mpf_Gram::add_columns: shape");
    if(!refs_ready_)
      {
        make_refs<<<nblocks(N_), threads, 0, stream_>>>(
          reinterpret_cast<unsigned long long *>(d_top_), d_Eref_, N_, D_);
        MG_CHECK(cudaGetLastError());
        refs_ready_ = true;
      }
    const int64_t ld = (P.rows + 15) / 16 * 16;
    G_.add_residues(ld, [&](int i0, int gc, int8_t *R, int64_t plane) {
      const size_t sm = size_t(gc) * W_ * 4;
      const int64_t grid = nblocks(ld * N_);
      const bool narrow = false;
      MG_RESIDUES(P.m, P.e, L_, P.rows, N_, ld, P.plane ? P.plane : P.rows * P.cols, 0, d_Eref_,
                  d_ctab_ + int64_t(i0) * W_, d_ctop_ + int64_t(i0) * 32,
                  G_.device_primes() + i0, G_.device_minv() + i0, gc, R, plane,
                  0, 0, 0, map, 0, 0, P.ld, true);
      MG_CHECK(cudaGetLastError());
    });
  }

  void Mpf_Gram::add_structured(const Mpf_Matrix &P, int64_t max_rows)
  {
    const int64_t Np = (N_ + 31) / 32 * 32;
    add_structured(std::vector<Mpf_Matrix>{P}, max_rows > 0 ? max_rows * Np : 0);
  }

  void Mpf_Gram::add_structured(const std::vector<Mpf_Matrix> &Ps,
                                int64_t max_plane, int test_skip_group)
  {
    int64_t Rmax = 0, Rtot = 0;
    for(const auto &P : Ps)
      {
        if(P.L != L_ || P.cols != N_ || tile_rows_)
          throw std::invalid_argument("Mpf_Gram::add_structured: shape");
        Rmax = std::max(Rmax, P.rows);
        Rtot += P.rows;
      }
    if(Rtot == 0)
      return;
    if(!refs_ready_)
      {
        make_refs<<<nblocks(N_), threads, 0, stream_>>>(
          reinterpret_cast<unsigned long long *>(d_top_), d_Eref_, N_, D_);
        MG_CHECK(cudaGetLastError());
        refs_ready_ = true;
      }
    tic();
    const int Np = (N_ + 31) / 32 * 32;
    int32_t *d_nnz = nullptr, *d_cols = nullptr, *d_rows = nullptr;
    unsigned long long *d_h1 = nullptr, *d_h2 = nullptr, *d_bad = nullptr;
    uint8_t *d_mask = nullptr;
    MG_CHECK(cudaMalloc(&d_nnz, size_t(Rmax) * 4));
    MG_CHECK(cudaMalloc(&d_h1, size_t(Rmax) * 8));
    MG_CHECK(cudaMalloc(&d_h2, size_t(Rmax) * 8));
    MG_CHECK(cudaMalloc(&d_cols, size_t(Np) * 4));
    MG_CHECK(cudaMalloc(&d_mask, size_t(N_)));
    MG_CHECK(cudaMalloc(&d_bad, 8));
    MG_CHECK(cudaMemsetAsync(d_bad, 0, 8, stream_));
    // groups of rows, over all the matrices, with the same number of nonzero
    // entries and the same hashes of their columns; in order of first appearance
    struct Part
    {
      int mat;
      int64_t off; // of its rows in the group's list
      int64_t n;
    };
    struct Group
    {
      int nnz;
      std::vector<Part> parts;
      std::vector<int32_t> rows; // row within its matrix, parts concatenated
    };
    std::map<std::pair<unsigned long long, unsigned long long>, int> index;
    std::vector<Group> groups;
    {
      std::vector<int32_t> nnz(Rmax);
      std::vector<unsigned long long> h1(Rmax), h2(Rmax);
      for(size_t q = 0; q < Ps.size(); ++q)
        {
          const auto &P = Ps[q];
          const int64_t R = P.rows, ld = P.ld ? P.ld : P.rows;
          if(R == 0)
            continue;
          row_pattern<<<nblocks(R), threads, 0, stream_>>>(P.e, R, N_, ld, d_nnz,
                                                           d_h1, d_h2);
          MG_CHECK(cudaGetLastError());
          MG_CHECK(cudaMemcpyAsync(nnz.data(), d_nnz, size_t(R) * 4, cudaMemcpyDeviceToHost, stream_));
          MG_CHECK(cudaMemcpyAsync(h1.data(), d_h1, size_t(R) * 8, cudaMemcpyDeviceToHost, stream_));
          MG_CHECK(cudaMemcpyAsync(h2.data(), d_h2, size_t(R) * 8, cudaMemcpyDeviceToHost, stream_));
          MG_CHECK(cudaStreamSynchronize(stream_));
          for(int64_t r = 0; r < R; ++r)
            {
              if(nnz[r] == 0)
                continue;
              const auto key
                = std::make_pair(h1[r], h2[r] ^ (unsigned long long)nnz[r]);
              auto it = index.find(key);
              if(it == index.end())
                {
                  it = index.emplace(key, int(groups.size())).first;
                  groups.emplace_back();
                  groups.back().nnz = nnz[r];
                }
              auto &g = groups[it->second];
              if(g.parts.empty() || g.parts.back().mat != int(q))
                g.parts.push_back(Part{int(q), int64_t(g.rows.size()), 0});
              g.rows.push_back(int32_t(r));
              ++g.parts.back().n;
            }
        }
    }
    size_t most = 1;
    for(const auto &g : groups)
      most = std::max(most, g.rows.size());
    // Every product pads its rows to a multiple of 16, and the residue basis
    // was chosen for a bounded number of rows, padding included. With very many
    // groups (zero patterns that few rows share) the padding would pass that
    // bound, and the dense product is the better one anyway: take it instead.
    const auto step_of = [&](int nnz) {
      int64_t step = int64_t(1) << 17;
      if(max_plane > 0)
        step = std::min(step, std::max<int64_t>(
                                16, max_plane / ((nnz + 31) / 32 * 32) / 16 * 16));
      return step;
    };
    int64_t padded = 0;
    for(const auto &g : groups)
      {
        const int64_t total = int64_t(g.rows.size()), step = step_of(g.nnz);
        padded += total / step * step + (total % step + 15) / 16 * 16;
      }
    if(G_.rows_added() + padded > G_.rows_bound() && test_skip_group < 0)
      {
        toc("structure: groups of rows");
        for(void *p : {(void *)d_nnz, (void *)d_h1, (void *)d_h2, (void *)d_cols,
                       (void *)d_mask, (void *)d_bad})
          cudaFree(p);
        for(const auto &P : Ps)
          {
            const int64_t rp
              = max_plane > 0 ? std::max<int64_t>(16, max_plane / Np / 16 * 16)
                              : std::max<int64_t>(P.rows, 16);
            for(int64_t row = 0; row < P.rows; row += rp)
              {
                Mpf_Matrix panel = P;
                panel.m += row;
                panel.e += row;
                panel.rows = std::min<int64_t>(rp, P.rows - row);
                panel.ld = P.ld ? P.ld : P.rows;
                panel.plane = P.plane ? P.plane : P.rows * P.cols;
                add_columns(panel, nullptr);
              }
          }
        structured_fraction_ = 1;
        return;
      }
    MG_CHECK(cudaMalloc(&d_rows, most * 4));
    toc("structure: groups of rows");
    std::vector<uint8_t> mask(N_);
    std::vector<int32_t> cols(Np);
    double macs = 0;
    for(const auto &g : groups)
      {
        if(test_skip_group >= 0 && &g - groups.data() == test_skip_group)
          continue;
        tic();
        // the group's columns, from its first row
        const auto &P0 = Ps[g.parts[0].mat];
        row_mask<<<nblocks(N_), threads, 0, stream_>>>(
          P0.e, g.rows[0], N_, P0.ld ? P0.ld : P0.rows, d_mask);
        MG_CHECK(cudaGetLastError());
        MG_CHECK(cudaMemcpyAsync(mask.data(), d_mask, size_t(N_), cudaMemcpyDeviceToHost, stream_));
        MG_CHECK(cudaStreamSynchronize(stream_));
        int nc = 0;
        for(int j = 0; j < N_; ++j)
          if(mask[j])
            cols[nc++] = j;
        if(nc != g.nnz)
          throw std::runtime_error("Mpf_Gram::add_structured: a row changed");
        const int ncp = (nc + 31) / 32 * 32;
        for(int j = nc; j < ncp; ++j)
          cols[j] = -1;
        MG_CHECK(cudaMemcpyAsync(d_cols, cols.data(), size_t(ncp) * 4, cudaMemcpyHostToDevice, stream_));
        MG_CHECK(cudaMemcpyAsync(d_rows, g.rows.data(), g.rows.size() * 4, cudaMemcpyHostToDevice, stream_));
        for(const auto &part : g.parts)
          {
            const auto &P = Ps[part.mat];
            rows_outside_mask<<<nblocks(part.n), threads, 0, stream_>>>(
              P.e, d_rows + part.off, part.n, N_, P.ld ? P.ld : P.rows, d_mask,
              d_bad);
            MG_CHECK(cudaGetLastError());
          }
        // the host buffers must outlive the copies
        MG_CHECK(cudaStreamSynchronize(stream_));
        toc("structure: columns and check");
        const int64_t total = int64_t(g.rows.size()), step = step_of(g.nnz);
        for(int64_t r0 = 0; r0 < total; r0 += step)
          {
            const int64_t nr = std::min(step, total - r0);
            const int64_t ldp = (nr + 15) / 16 * 16;
            G_.add_residues(
              ldp,
              [&](int i0, int gc, int8_t *Rp, int64_t plane) {
                const size_t sm = size_t(gc) * W_ * 4;
                const bool narrow = false;
                for(const auto &part : g.parts)
                  {
                    const int64_t a = std::max(part.off, r0),
                                  b = std::min(part.off + part.n, r0 + nr);
                    if(a >= b)
                      continue;
                    const auto &P = Ps[part.mat];
                    // the part that ends the panel also writes its zero padding
                    const int64_t count = b - a,
                                  win = count + (b == r0 + nr ? ldp - nr : 0);
                    const int64_t grid = nblocks(win * ncp);
                    MG_RESIDUES(P.m, P.e, L_, count, ncp, ldp,
                                P.plane ? P.plane : P.rows * P.cols, a - r0,
                                d_Eref_, d_ctab_ + int64_t(i0) * W_,
                                d_ctop_ + int64_t(i0) * 32,
                                G_.device_primes() + i0, G_.device_minv() + i0,
                                gc, Rp, plane, 0, 0, 0, d_cols, 0, win,
                                P.ld ? P.ld : P.rows, false, d_rows + a);
                    MG_CHECK(cudaGetLastError());
                  }
              },
              d_cols, nc);
            macs += double(nr) * nc * nc;
          }
      }
    structured_fraction_ = macs / (double(Rtot) * N_ * N_);
    unsigned long long bad = 0;
    MG_CHECK(cudaMemcpyAsync(&bad, d_bad, 8, cudaMemcpyDeviceToHost, stream_));
    MG_CHECK(cudaStreamSynchronize(stream_));
    for(void *p : {(void *)d_nnz, (void *)d_h1, (void *)d_h2, (void *)d_cols,
                   (void *)d_rows, (void *)d_mask, (void *)d_bad})
      cudaFree(p);
    if(bad)
      throw std::runtime_error("Mpf_Gram::add_structured: rows of one group "
                               "do not share their nonzero columns");
  }

  void Mpf_Gram::finish(int32_t *d_m, int64_t *d_e)
  {
    if(!refs_ready_)
      {
        make_refs<<<nblocks(N_), threads, 0, stream_>>>(
          reinterpret_cast<unsigned long long *>(d_top_), d_Eref_, N_, D_);
        MG_CHECK(cudaGetLastError());
      }
    if(!d_Qint_)
      MG_CHECK(cudaMalloc(&d_Qint_, size_t(G_.limbs_out()) * G_.packed_size() * 4));
    G_.finish(d_Qint_);
    tic();
    if(tile_rows_)
      normalize_rect<<<nblocks(G_.packed_size()), threads, 0, stream_>>>(
        d_Qint_, G_.limbs_out(), tile_rows_, tile_cols_, d_Eref_, L_, d_m, d_e);
    else
      normalize_packed<<<nblocks(G_.packed_size()), threads, 0, stream_>>>(
        d_Qint_, G_.limbs_out(), G_.packed_size(), N_, d_Eref_, L_, d_m, d_e);
    MG_CHECK(cudaGetLastError());
    MG_CHECK(cudaMemsetAsync(d_top_, 0, N_ * sizeof(int64_t), stream_));
    refs_ready_ = false;
    toc("round Q to floats");
  }

  Mpf_Gemm::Mpf_Gemm(int m, int n, int k, int batch, int L, int digits,
                     Gram_Options options, int panel, cudaStream_t stream)
      : m_(m), n_(n), k_(k), kp_((k + 15) / 16 * 16), mp_((m + 3) / 4 * 4),
        batch_(batch), L_(L), D_(digits), fast_rounding_(options.fast_rounding),
        G_(mp_, n, kp_, batch, digits, digits, options, panel, stream),
        stream_(stream), timing_(options.timing)
  {
    if(L > LMAX || 8 * digits > 32 * L + 34 || G_.limbs_out() > 96)
      throw std::invalid_argument("Mpf_Gemm: sizes");
    const auto &pr = G_.basis().primes;
    const int CK = L + 3;
    std::vector<uint32_t> ct(pr.size() * CK);
    for(size_t q = 0; q < pr.size(); ++q)
      {
        unsigned long long v = 1, mm = pr[q];
        for(int w = 0; w < CK; ++w)
          {
            ct[q * CK + w] = uint32_t(v);
            v = (v << 32) % mm;
          }
      }
    MG_CHECK(cudaMalloc(&d_ctab_, ct.size() * 4));
    MG_CHECK(cudaMemcpy(d_ctab_, ct.data(), ct.size() * 4, cudaMemcpyHostToDevice));
    MG_CHECK(cudaMalloc(&d_topA_, size_t(batch) * m * 8));
    MG_CHECK(cudaMalloc(&d_topB_, size_t(batch) * n * 8));
    MG_CHECK(cudaMalloc(&d_EA_, size_t(batch) * m * 8));
    MG_CHECK(cudaMalloc(&d_EB_, size_t(batch) * n * 8));
    MG_CHECK(cudaEventCreate(&ev0_));
    MG_CHECK(cudaEventCreate(&ev1_));
  }

  Mpf_Gemm::~Mpf_Gemm()
  {
    for(void *p : {(void *)d_ctab_, (void *)d_topA_, (void *)d_topB_,
                   (void *)d_EA_, (void *)d_EB_, (void *)d_exact_,
                   (void *)d_colmap_})
      cudaFree(p);
    cudaEventDestroy(ev0_);
    cudaEventDestroy(ev1_);
  }

  void Mpf_Gemm::tic()
  {
    if(timing_)
      MG_CHECK(cudaEventRecord(ev0_, stream_));
  }

  void Mpf_Gemm::toc(const std::string &phase)
  {
    if(!timing_)
      return;
    MG_CHECK(cudaEventRecord(ev1_, stream_));
    MG_CHECK(cudaEventSynchronize(ev1_));
    float ms = 0;
    MG_CHECK(cudaEventElapsedTime(&ms, ev0_, ev1_));
    ms_[phase] += ms;
  }

  void Mpf_Gemm::multiply(const Mpf_Matrix &A, const Mpf_Matrix &B,
                          int32_t *d_cm, int64_t *d_ce, int triangles, bool flat)
  {
    // (Product_Same_Operands implies A = B, then the same column exponents)
    const bool same = (triangles & Product_Same_Operands) && m_ == n_;
    alignments(A, B, same);
    const int64_t plA = A.plane ? A.plane : int64_t(batch_) * k_ * m_,
                  plB = B.plane ? B.plane : int64_t(batch_) * k_ * n_;
    const int64_t bsA = A.bstride ? A.bstride : int64_t(k_) * m_,
                  bsB = B.bstride ? B.bstride : int64_t(k_) * n_;
    const int64_t ldA = A.ld ? A.ld : k_, ldB = B.ld ? B.ld : k_;
    const int64_t oplane = out_plane_, obs = out_bstride_, old = out_ld_;
    out_plane_ = out_bstride_ = out_ld_ = 0;
    const int64_t *EB = same ? d_EA_ : d_EB_;
    const int CK = L_ + 3;
    auto launch = [&](const int32_t *mm, const int64_t *ee, int64_t cols,
                      int64_t pl, int64_t in_bs, int64_t in_ld, const int64_t *Eref,
                      int64_t eref_bs, int64_t r_bs, int i0, int gc, int8_t *R,
                      int64_t plane) {
      const size_t sm = size_t(gc) * CK * 4;
      const int64_t nt = int64_t(kp_) * cols;
      const dim3 grid(unsigned(nblocks(nt)), unsigned(batch_));
      const bool narrow = 8 * D_ <= 32 * L_;
      MG_RESIDUES(mm, ee, L_, k_, cols, kp_, pl, 0, Eref,
                  d_ctab_ + int64_t(i0) * CK, nullptr, G_.device_primes() + i0,
                  G_.device_minv() + i0, gc, R, plane, in_bs, eref_bs, r_bs,
                  nullptr, 0, 0, in_ld);
      MG_CHECK(cudaGetLastError());
    };
    G_.multiply_with(
      [&](int i0, int gc, int8_t *RA, int64_t planeA) {
        if(mp_ != m_)
          MG_CHECK(cudaMemsetAsync(RA, 0, size_t(3 * gc) * planeA, stream_));
        launch(A.m, A.e, m_, plA, bsA, ldA, d_EA_, int64_t(m_),
               int64_t(kp_) * mp_, i0, gc, RA, planeA);
      },
      [&](int i0, int gc, int j0, int pc, int8_t *RB, int64_t planeB) {
        launch(B.m + int64_t(j0) * ldB, B.e + int64_t(j0) * ldB, pc, plB, bsB,
               ldB, EB + j0, int64_t(n_), int64_t(kp_) * pc, i0, gc, RB, planeB);
      },
      nullptr,
      [&](const int32_t *panel, int64_t cplane, int j0, int pc) {
        const int64_t total = int64_t(batch_) * m_ * n_;
        const int64_t row0 = (triangles & Product_Lower_Only) ? j0 : 0;
        const bool negate = (triangles & Product_Negate) != 0;
        const int W = G_.limbs_out();
        if(fast_rounding_ && is_compiled_L(L_) && W <= rounding_regs_wide(L_))
          {
            MG_ROUND_REG(panel, W, cplane, mp_, m_, n_, total, d_EA_, EB, d_cm, d_ce,
                         j0, pc, row0, negate, nullptr, G_.exp_shift(), flat,
                         oplane, obs, old);
          }
        else
          normalize_blocks<<<nblocks(int64_t(batch_) * (m_ - row0) * pc), threads, 0,
                             stream_>>>(panel, W, cplane, mp_, m_, n_, total, d_EA_,
                                        EB, L_, d_cm, d_ce, j0, pc, row0, negate,
                                        nullptr, G_.exp_shift(), flat, oplane, obs,
                                        old);
        MG_CHECK(cudaGetLastError());
      }, triangles);
  }

  void Mpf_Gemm::multiply_stored(const Rns_Gemm::Stored_A &a,
                                 const Rns_Gemm::Stored_B &b, const int64_t *EA,
                                 const int64_t *EB, int32_t *d_cm, int64_t *d_ce,
                                 bool negate)
  {
    if(batch_ != 1 || mp_ != m_ || kp_ != k_)
      throw std::invalid_argument("Mpf_Gemm::multiply_stored: shapes");
    const int64_t oplane = out_plane_, obs = out_bstride_, old = out_ld_;
    out_plane_ = out_bstride_ = out_ld_ = 0;
    G_.multiply_stored(a, b, [&](const int32_t *panel, int64_t cplane, int j0, int pc) {
      const int64_t total = int64_t(m_) * n_;
      const int W = G_.limbs_out();
      if(fast_rounding_ && is_compiled_L(L_) && W <= rounding_regs_wide(L_))
        {
          MG_ROUND_REG(panel, W, cplane, mp_, m_, n_, total, EA, EB, d_cm, d_ce,
                       j0, pc, 0, negate, nullptr, G_.exp_shift(), false,
                       oplane, obs, old);
        }
      else
        normalize_blocks<<<nblocks(int64_t(m_) * pc), threads, 0, stream_>>>(
          panel, W, cplane, mp_, m_, n_, total, EA, EB, L_, d_cm, d_ce, j0, pc,
          0, negate, nullptr, G_.exp_shift(), false, oplane, obs, old);
      MG_CHECK(cudaGetLastError());
    });
  }

  void Mpf_Gemm::stored_residues(const Mpf_Matrix &A, const int64_t *Eref,
                                 int8_t *R, int64_t ld, int64_t r_off,
                                 int64_t plane)
  {
    if(A.L != L_ || A.rows > ld)
      throw std::invalid_argument("Mpf_Gemm::stored_residues: shapes");
    const int r = int(G_.basis().primes.size()), g = G_.prime_group(),
              CK = L_ + 3;
    const int64_t pl = A.plane ? A.plane : A.rows * A.cols;
    const int64_t in_ld = A.ld ? A.ld : A.rows;
    for(int i0 = 0; i0 < r; i0 += g)
      {
        const int gc = std::min(g, r - i0);
        const size_t sm = size_t(gc) * CK * 4;
        const dim3 grid(unsigned(nblocks(A.rows * A.cols)), 1u);
        const bool narrow = 8 * D_ <= 32 * L_;
        MG_RESIDUES(A.m, A.e, L_, A.rows, A.cols, ld, pl, r_off, Eref,
                    d_ctab_ + int64_t(i0) * CK, nullptr, G_.device_primes() + i0,
                    G_.device_minv() + i0, gc, R + int64_t(3) * i0 * plane, plane,
                    0, 0, 0, nullptr, 0, A.rows, in_ld, true);
        MG_CHECK(cudaGetLastError());
      }
  }

  void Mpf_Gemm::multiply_groups(const Mpf_Matrix &A, const Mpf_Matrix &B,
                                 const std::vector<Column_Group> &groups,
                                 int32_t *d_cm, int64_t *d_ce, bool flat)
  {
    if(A.ld || B.ld)
      throw std::invalid_argument("Mpf_Gemm::multiply_groups: views");
    alignments(A, B, false);
    if(!d_colmap_)
      MG_CHECK(cudaMalloc(&d_colmap_, size_t(n_) * 4));
    // the groups' columns in one list, cut into panels of at most the width
    // the planner chose
    std::vector<int32_t> colmap;
    std::vector<Product_Panel> panels;
    const int np = G_.panel_width();
    for(const auto &g : groups)
      for(size_t c0 = 0; c0 < g.cols.size(); c0 += np)
        {
          Product_Panel p;
          p.j0 = int(colmap.size());
          p.pc = int(std::min(size_t(np), g.cols.size() - c0));
          p.row0 = p.first = g.first;
          p.last = g.last;
          colmap.insert(colmap.end(), g.cols.begin() + c0, g.cols.begin() + c0 + p.pc);
          panels.push_back(std::move(p));
        }
    if(colmap.empty())
      return;
    MG_CHECK(cudaMemcpy(d_colmap_, colmap.data(), colmap.size() * 4,
                        cudaMemcpyHostToDevice));
    const int64_t plA = int64_t(batch_) * k_ * m_, plB = int64_t(batch_) * k_ * n_;
    const int CK = L_ + 3;
    G_.multiply_panels(
      [&](int i0, int gc, int8_t *RA, int64_t planeA) {
        const size_t sm = size_t(gc) * CK * 4;
        const dim3 grid(unsigned(nblocks(int64_t(kp_) * m_)), unsigned(batch_));
        const bool narrow = 8 * D_ <= 32 * L_;
        if(mp_ != m_)
          MG_CHECK(cudaMemsetAsync(RA, 0, size_t(3 * gc) * planeA, stream_));
        MG_RESIDUES(A.m, A.e, L_, k_, m_, kp_, plA, 0, d_EA_,
                    d_ctab_ + int64_t(i0) * CK, nullptr, G_.device_primes() + i0,
                    G_.device_minv() + i0, gc, RA, planeA, int64_t(k_) * m_,
                    int64_t(m_), int64_t(kp_) * mp_);
        MG_CHECK(cudaGetLastError());
      },
      [&](int i0, int gc, const Product_Panel &p, int8_t *RB, int64_t planeB) {
        const size_t sm = size_t(gc) * CK * 4;
        const int64_t win = p.last - p.first;
        const dim3 grid(unsigned(nblocks(win * p.pc)), unsigned(batch_));
        const bool narrow = 8 * D_ <= 32 * L_;
        MG_RESIDUES(B.m, B.e, L_, k_, p.pc, kp_, plB, 0, d_EB_,
                    d_ctab_ + int64_t(i0) * CK, nullptr, G_.device_primes() + i0,
                    G_.device_minv() + i0, gc, RB, planeB, int64_t(k_) * n_,
                    int64_t(n_), int64_t(kp_) * p.pc, d_colmap_ + p.j0, p.first,
                    win);
        MG_CHECK(cudaGetLastError());
      },
      [&](const int32_t *panel, int64_t cplane, const Product_Panel &p) {
        const int64_t total = int64_t(batch_) * m_ * n_;
        const int W = G_.limbs_out();
        if(fast_rounding_ && is_compiled_L(L_) && W <= rounding_regs_wide(L_))
          {
            MG_ROUND_REG(panel, W, cplane, mp_, m_, n_, total, d_EA_, d_EB_, d_cm,
                         d_ce, p.j0, p.pc, p.row0, false, d_colmap_, G_.exp_shift(),
                         flat);
          }
        else
          normalize_blocks<<<nblocks(int64_t(batch_) * (m_ - p.row0) * p.pc), threads,
                             0, stream_>>>(panel, W, cplane, mp_, m_, n_, total,
                                           d_EA_, d_EB_, L_, d_cm, d_ce, p.j0, p.pc,
                                           p.row0, false, d_colmap_, G_.exp_shift(),
                                           flat);
        MG_CHECK(cudaGetLastError());
      },
      panels);
  }

  void Mpf_Gemm::alignments(const Mpf_Matrix &A, const Mpf_Matrix &B, bool same)
  {
    if(A.rows != k_ || A.cols != m_ || B.rows != k_ || B.cols != n_
       || A.L != L_ || B.L != L_)
      throw std::invalid_argument("Mpf_Gemm::multiply: shapes");
    tic();
    const int64_t plA = A.plane ? A.plane : int64_t(batch_) * k_ * m_,
                  plB = B.plane ? B.plane : int64_t(batch_) * k_ * n_;
    const int64_t bsA = A.bstride ? A.bstride : int64_t(k_) * m_,
                  bsB = B.bstride ? B.bstride : int64_t(k_) * n_;
    const int64_t ldA = A.ld ? A.ld : k_, ldB = B.ld ? B.ld : k_;
    if(k_ <= 4096)
      {
        col_refs<<<dim3(unsigned(m_), unsigned(batch_)), 256, 0, stream_>>>(
          A.m, A.e, L_, k_, plA, D_, d_EA_, bsA, int64_t(m_), ldA);
        if(!same)
          col_refs<<<dim3(unsigned(n_), unsigned(batch_)), 256, 0, stream_>>>(
            B.m, B.e, L_, k_, plB, D_, d_EB_, bsB, int64_t(n_), ldB);
        MG_CHECK(cudaGetLastError());
        toc("column maxima");
        return;
      }
    MG_CHECK(cudaMemsetAsync(d_topA_, 0, size_t(batch_) * m_ * 8, stream_));
    MG_CHECK(cudaMemsetAsync(d_topB_, 0, size_t(batch_) * n_ * 8, stream_));
    col_tops<<<dim3(unsigned(m_), unsigned((k_ + 4095) / 4096), unsigned(batch_)),
               256, 0, stream_>>>(A.m, A.e, L_, k_, m_, plA,
                                  reinterpret_cast<unsigned long long *>(d_topA_),
                                  bsA, int64_t(m_), ldA);
    if(!same)
      col_tops<<<dim3(unsigned(n_), unsigned((k_ + 4095) / 4096), unsigned(batch_)),
                 256, 0, stream_>>>(B.m, B.e, L_, k_, n_, plB,
                                    reinterpret_cast<unsigned long long *>(d_topB_),
                                    bsB, int64_t(n_), ldB);
    make_refs<<<nblocks(int64_t(batch_) * m_), threads, 0, stream_>>>(
      reinterpret_cast<unsigned long long *>(d_topA_), d_EA_, int64_t(batch_) * m_, D_);
    if(!same)
      make_refs<<<nblocks(int64_t(batch_) * n_), threads, 0, stream_>>>(
        reinterpret_cast<unsigned long long *>(d_topB_), d_EB_, int64_t(batch_) * n_, D_);
    MG_CHECK(cudaGetLastError());
    toc("column maxima");
  }
}

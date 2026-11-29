// GPU backend for SDPB: batched block Cholesky with explicit inverses, and
// P = L^-1 B as products.  See Block_Factor.hxx.  Based on SDPviBe by Antoine
// Tilloy (https://github.com/AntoineTilloy/SDPviBe), the prototype of this
// backend: sdpvibe/linalg.py (chol_inv), sdpvibe/mpf.py (Chol: power-of-two
// equilibration, mpf_add), sdpvibe/basecase.py (leaves).  Portions adapted from
// SDPviBe, Copyright (c) 2026 Antoine Tilloy, MIT License
// (docs/GPU_backend_credits.md).

#include "Block_Factor.hxx"
#include "basecase.cuh"
#include "leaf_fused.cuh"
#include "../rns/Limb_Sizes.hxx"
#include "../rns/Rns_Basis.hxx"
#include "../rns/rns_kernels.cuh"
#include "../solver/Mpf_Ops.hxx"


#include <chrono>
#include <future>
#include <cuda.h>
#include <nvtx3/nvToolsExt.h>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <tuple>
#include <stdexcept>
#include <vector>

#define BF_CHECK(x)                                                           \
  do                                                                          \
    {                                                                         \
      cudaError_t e_ = (x);                                                   \
      if(e_ != cudaSuccess)                                                   \
        {                                                                     \
          std::ostringstream ss_;                                             \
          ss_ << __FILE__ << ":" << __LINE__ << ": "                          \
              << cudaGetErrorString(e_);                                      \
          throw std::runtime_error(ss_.str());                                \
        }                                                                     \
  } while(0)

namespace sdpb_gpu
{
  namespace
  {
    constexpr int TH = 256;
    constexpr int LM = 64; // max limbs of a float
    constexpr int WM = 96; // max limbs of a wide integer
    int64_t nb(int64_t n)
    { return (n + TH - 1) / TH; }

    __device__ void negate(uint32_t *a, int n)
    {
      unsigned long long c = 1;
      for(int k = 0; k < n; ++k)
        {
          unsigned long long t = (unsigned long long)(~a[k]) + c;
          a[k] = uint32_t(t);
          c = t >> 32;
        }
    }
    __device__ int bitlen(const uint32_t *a, int n)
    {
      for(int k = n - 1; k >= 0; --k)
        if(a[k])
          return 32 * k + 32 - __clz(a[k]);
      return 0;
    }
    // dst[0..nd) = round_half_up(src / 2^s) for magnitudes (s > 0), or
    // src * 2^-s (s <= 0) (SDPviBe mpf.py shift_mag)
    __device__ void
    shift_mag(const uint32_t *src, int ns, long long s, uint32_t *dst, int nd)
    {
      if(s > 0)
        {
          long long q = s >> 5;
          int r = int(s & 31);
          for(int k = 0; k < nd; ++k)
            {
              long long i0 = q + k, i1 = q + k + 1;
              uint32_t lo = i0 < ns ? src[i0] : 0, hi = i1 < ns ? src[i1] : 0;
              dst[k] = r ? ((lo >> r) | (hi << (32 - r))) : lo;
            }
          long long sb = s - 1, qb = sb >> 5;
          int rb = int(sb & 31);
          unsigned long long c = (qb < ns) ? ((src[qb] >> rb) & 1u) : 0;
          for(int k = 0; k < nd && c; ++k)
            {
              unsigned long long t = (unsigned long long)dst[k] + c;
              dst[k] = uint32_t(t);
              c = t >> 32;
            }
        }
      else
        {
          long long t = -s, q = t >> 5;
          int r = int(t & 31);
          for(int k = 0; k < nd; ++k)
            {
              long long i0 = k - q, i1 = k - q - 1;
              uint32_t lo = (i0 >= 0 && i0 < ns) ? src[i0] : 0,
                       lo2 = (i1 >= 0 && i1 < ns) ? src[i1] : 0;
              dst[k] = r ? ((lo << r) | (lo2 >> (32 - r))) : lo;
            }
        }
    }
    // normalized float from a two's complement integer a (n limbs) * 2^base
    __device__ void
    store_norm(uint32_t *a, int n, long long base, int L, int32_t *m,
               int64_t plane, int64_t idx, int64_t *e)
    {
      bool ng = int32_t(a[n - 1]) < 0;
      if(ng)
        negate(a, n);
      int bl = bitlen(a, n);
      if(bl == 0)
        {
          for(int t = 0; t < L; ++t)
            m[(int64_t)t * plane + idx] = 0;
          e[idx] = MPF_EZ;
          return;
        }
      const int NBb = 32 * L - 2;
      long long s = bl - NBb;
      uint32_t r[LM + 1];
      shift_mag(a, n, s, r, L + 1);
      if(bitlen(r, L + 1) > NBb) // rounding carried to 2^NB
        {
          shift_mag(a, n, s + 1, r, L + 1);
          s += 1;
        }
      if(ng)
        negate(r, L);
      for(int t = 0; t < L; ++t)
        m[(int64_t)t * plane + idx] = int32_t(r[t]);
      e[idx] = base + s;
    }

    // one thread block per 16 x 16 tile, so that it reads and writes 16 lines
    // per limb plane instead of reading 16 and writing 256 (grid: x = tile
    // columns, y = tile rows, z = batch)
    __global__ void
    k_transpose(const int32_t *__restrict__ am, const int64_t *__restrict__ ae,
                int L, int batch, int64_t R, int64_t C, int64_t apl, int64_t abs,
                int64_t ald, int32_t *__restrict__ tm, int64_t *__restrict__ te)
    {
      const int64_t i = blockIdx.y * 16 + threadIdx.x % 16,
                    j = blockIdx.x * 16 + threadIdx.x / 16;
      if(i >= R || j >= C)
        return;
      const int64_t tot = int64_t(batch) * R * C, b = blockIdx.z;
      const int64_t idx = b * abs + j * ald + i; // A(i, j)
      const int64_t out = b * R * C + i * C + j; // T(j, i), T has C rows
      te[out] = ae[idx];
      for(int t = 0; t < L; ++t)
        tm[(int64_t)t * tot + out] = am[(int64_t)t * apl + idx];
    }

    __global__ void
    k_sub(const int32_t *__restrict__ sm, const int64_t *__restrict__ se,
          int64_t splane, int64_t R, int64_t C, int64_t r0, int64_t c0,
          int32_t *__restrict__ dm, int64_t *__restrict__ de, int64_t dplane,
          int64_t h, int64_t w, int L, int batch, bool insert)
    {
      const int64_t idx = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(idx >= int64_t(batch) * h * w)
        return;
      const int64_t b = idx / (h * w), rem = idx % (h * w);
      const int64_t ii = rem % h, jj = rem / h;
      const int64_t sidx = b * R * C + (c0 + jj) * R + r0 + ii;
      if(!insert)
        {
          de[idx] = se[sidx];
          for(int t = 0; t < L; ++t)
            dm[(int64_t)t * dplane + idx] = sm[(int64_t)t * splane + sidx];
        }
      else
        {
          // here (dm, de) is the small block and (sm, se) the large one
          const_cast<int64_t *>(se)[sidx] = de[idx];
          for(int t = 0; t < L; ++t)
            const_cast<int32_t *>(sm)[(int64_t)t * splane + sidx]
              = dm[(int64_t)t * dplane + idx];
        }
    }

    // C = A + sgn B, normalized (SDPviBe mpf.py mpf_add)
    // grid: x = columns, y = slices of 256 rows, z = blocks. Each operand has
    // its own layout. lower: entries above the diagonal are left alone.
    struct Layout
    {
      int64_t plane, bstride, ld;
    };
    __global__ void
    k_add(const int32_t *Am, const int64_t *Ae, Layout la, const int32_t *Bm,
          const int64_t *Be, Layout lb, int sgn, int L, int64_t rows, int32_t *Om,
          int64_t *Oe, Layout lo, bool lower)
    {
      const int64_t row = blockIdx.y * int64_t(blockDim.x) + threadIdx.x,
                    col = blockIdx.x, z = blockIdx.z;
      if(row >= rows || (lower && row < col))
        return;
      const int64_t ia = z * la.bstride + col * la.ld + row,
                    ib = z * lb.bstride + col * lb.ld + row,
                    io = z * lo.bstride + col * lo.ld + row;
      uint32_t a[LM], b[LM], wa[LM + 2], wb[LM + 2];
      for(int k = 0; k < L; ++k)
        {
          a[k] = uint32_t(Am[(int64_t)k * la.plane + ia]);
          b[k] = uint32_t(Bm[(int64_t)k * lb.plane + ib]);
        }
      bool na = a[L - 1] >> 31, nbg = ((b[L - 1] >> 31) != 0) ^ (sgn < 0);
      if(a[L - 1] >> 31)
        negate(a, L);
      if(b[L - 1] >> 31)
        negate(b, L);
      long long ea = Ae[ia], eb = Be[ib];
      if(bitlen(a, L) == 0)
        ea = MPF_EZ;
      if(bitlen(b, L) == 0)
        eb = MPF_EZ;
      if(ea == MPF_EZ && eb == MPF_EZ)
        {
          for(int k = 0; k < L; ++k)
            Om[(int64_t)k * lo.plane + io] = 0;
          Oe[io] = MPF_EZ;
          return;
        }
      long long t = (ea > eb ? ea : eb) - 32;
      long long da = ea - t, db = eb - t;
      long long sa = da < -(long long)(32 * (L + 3)) ? 32 * (L + 3) : -da;
      long long sb2 = db < -(long long)(32 * (L + 3)) ? 32 * (L + 3) : -db;
      if(ea == MPF_EZ)
        for(int k = 0; k < L + 2; ++k)
          wa[k] = 0;
      else
        shift_mag(a, L, sa, wa, L + 2);
      if(eb == MPF_EZ)
        for(int k = 0; k < L + 2; ++k)
          wb[k] = 0;
      else
        shift_mag(b, L, sb2, wb, L + 2);
      if(na)
        negate(wa, L + 2);
      if(nbg)
        negate(wb, L + 2);
      unsigned long long c = 0;
      for(int k = 0; k < L + 2; ++k)
        {
          unsigned long long v = (unsigned long long)wa[k] + wb[k] + c;
          wa[k] = uint32_t(v);
          c = v >> 32;
        }
      store_norm(wa, L + 2, t, L, Om, lo.plane, io, Oe);
    }

    __global__ void k_zero_e(int64_t *e, int64_t n)
    {
      const int64_t i = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(i < n)
        e[i] = MPF_EZ;
    }

    __global__ void
    k_max_exp(const int64_t *e, int64_t rows, int64_t cols, int batch,
              int64_t bstride, int64_t ld, unsigned long long *out)
    {
      __shared__ long long v[256];
      long long mx = LLONG_MIN;
      const int64_t count = int64_t(batch) * rows * cols, per = rows * cols;
      for(int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
          q < count; q += int64_t(gridDim.x) * blockDim.x)
        {
          const int64_t rem = q % per, idx = (q / per) * bstride
                                             + (rem / rows) * ld + rem % rows;
          if(e[idx] != MPF_EZ)
            mx = max(mx, (long long)e[idx]);
        }
      v[threadIdx.x] = mx;
      __syncthreads();
      for(int d = 128; d; d /= 2)
        {
          if(threadIdx.x < d)
            v[threadIdx.x] = max(v[threadIdx.x], v[threadIdx.x + d]);
          __syncthreads();
        }
      if(threadIdx.x == 0)
        atomicMax(out, (unsigned long long)v[0] ^ 0x8000000000000000ULL);
    }

    // flags[j*buckets + i/16] = 1 for every nonzero entry (i, j) of any block
    // (grid: x = columns, y = slices of TH rows, z = blocks)
    __global__ void k_column_rows(const int64_t *__restrict__ e, int64_t R,
                                  int64_t C, int64_t buckets,
                                  uint8_t *__restrict__ flags)
    {
      const int64_t i = int64_t(blockIdx.y) * blockDim.x + threadIdx.x;
      if(i >= R)
        return;
      const int64_t j = blockIdx.x;
      if(e[int64_t(blockIdx.z) * R * C + j * R + i] != MPF_EZ)
        flags[j * buckets + i / 16] = 1;
    }

    // diagnostic: per block, the largest exponent of its entries
    __global__ void k_block_max_exp(const int64_t *e, int64_t rows, int64_t cols,
                                    int batch, int64_t bstride, int64_t ld,
                                    unsigned long long *out)
    {
      const int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x,
                    per = rows * cols;
      if(q >= batch * per)
        return;
      const int64_t rem = q % per, b = q / per,
                    idx = b * bstride + (rem / rows) * ld + rem % rows;
      if(e[idx] != MPF_EZ)
        atomicMax(out + b,
                  (unsigned long long)(long long)e[idx] ^ 0x8000000000000000ULL);
    }

    __global__ void k_unpack_symmetric(const int32_t *pm, const int64_t *pe,
                                       int32_t *m, int64_t *e, int n, int L)
    {
      int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      if(q >= int64_t(n) * n)
        return;
      int64_t i = q % n, j = q / n, hi = max(i, j), lo = min(i, j);
      int64_t p = lo * n - lo * (lo - 1) / 2 + hi - lo,
              packed = int64_t(n) * (n + 1) / 2;
      e[q] = pe[p];
      for(int t = 0; t < L; t++)
        m[int64_t(t) * n * n + q] = pm[int64_t(t) * packed + p];
    }

    // Exact power-of-two congruence. Mantissas are unchanged: only exponents
    // move. k_i = ceil(top(A_ii)/2), so (D A D)_ii < 1, D_ii = 2^-k_i.
    __global__ void k_equilibrate(const int64_t *ae, int64_t *be,
                                  int64_t *scale, int64_t n, int batch, int L)
    {
      int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      if(q >= int64_t(batch) * n * n)
        return;
      int64_t b = q / (n * n), i = q % n, j = (q / n) % n;
      int64_t ki = (ae[b * n * n + i * n + i] + 32LL * L - 1) >> 1;
      int64_t kj = (ae[b * n * n + j * n + j] + 32LL * L - 1) >> 1;
      if(j == 0)
        scale[b * n + i] = ki;
      be[q] = ae[q] == MPF_EZ ? MPF_EZ : ae[q] - ki - kj;
    }
    __global__ void k_unscale(int64_t *le, int64_t *xe, const int64_t *scale,
                              int64_t n, int batch)
    {
      int64_t q = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
      if(q >= int64_t(batch) * n * n)
        return;
      int64_t b = q / (n * n), i = q % n, j = (q / n) % n;
      // chol(A) = D^-1 chol(DAD); chol(A)^-1 = chol(DAD)^-1 D.
      if(le[q] != MPF_EZ)
        le[q] += scale[b * n + i];
      if(xe[q] != MPF_EZ)
        xe[q] -= scale[b * n + j];
    }

    // leaves: floats (batch tiles of 32 x 32) -> equilibrated wide fixed point
    // (row-major per tile, WL limbs, F = 32 LF fractional bits), row scales k_i
    // with a_ii < 2^(2 k_i)
    __global__ void
    k_leaf_in(const int32_t *__restrict__ m, const int64_t *__restrict__ e,
              int L, int tiles, int WL, int LF, int64_t pl, int64_t bs, int64_t ld,
              uint32_t *__restrict__ W, int64_t *__restrict__ kk)
    {
      const int64_t q = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(q >= int64_t(tiles) * 1024)
        return;
      const int64_t b = q / 1024, rem = q % 1024;
      const int i = int(rem % 32), j = int(rem / 32); // column-major input
      const int64_t idx = b * bs + j * ld + i;
      // the leaf reads the lower triangle only
      uint32_t *out = W + ((b * 32 + i) * 32 + j) * WL;
      if(i < j)
        {
          for(int t = 0; t < WL; ++t)
            out[t] = 0;
          return;
        }
      auto kdiag = [&](int r) -> long long {
        const int64_t d = b * bs + r * ld + r;
        // normalized: |m| has 32L-2 bits; a_rr < 2^(e + 32L - 2)
        long long top = e[d] + 32LL * L - 2;
        return (top + 1) >> 1; // ceil(top / 2), floor for negatives
      };
      const long long ki = kdiag(i), kj = kdiag(j);
      if(j == 0)
        kk[b * 32 + i] = ki;
      uint32_t a[LM], w[WM];
      for(int t = 0; t < L; ++t)
        a[t] = uint32_t(m[(int64_t)t * pl + idx]);
      if(e[idx] == MPF_EZ)
        {
          for(int t = 0; t < WL; ++t)
            out[t] = 0;
          return;
        }
      bool ng = int32_t(a[L - 1]) < 0;
      if(ng)
        negate(a, L);
      // value 2^(e - ki - kj) * a  ->  integer * 2^-F
      const long long s = -(e[idx] - ki - kj + 32LL * LF);
      shift_mag(a, L, s, w, WL);
      if(ng)
        negate(w, WL);
      for(int t = 0; t < WL; ++t)
        out[t] = w[t];
    }

    // leaf outputs: wide fixed point (row-major per tile) -> floats
    // (column-major), L_ij = l'_ij 2^(k_i) and X_ij = x'_ij 2^(-k_j), i >= j
    __global__ void
    k_leaf_out(const uint32_t *__restrict__ W, int WL, int LF,
               const int64_t *__restrict__ kk, int tiles, bool inverse, int L,
               int64_t pl, int64_t bs, int64_t ld, int32_t *__restrict__ m,
               int64_t *__restrict__ e)
    {
      const int64_t q = blockIdx.x * (int64_t)blockDim.x + threadIdx.x;
      if(q >= int64_t(tiles) * 1024)
        return;
      const int64_t b = q / 1024, rem = q % 1024;
      const int i = int(rem % 32), j = int(rem / 32);
      const int64_t idx = b * bs + j * ld + i;
      uint32_t w[WM];
      if(i < j)
        {
          for(int t = 0; t < L; ++t)
            m[(int64_t)t * pl + idx] = 0;
          e[idx] = MPF_EZ;
          return;
        }
      const uint32_t *in = W + ((b * 32 + i) * 32 + j) * WL;
      for(int t = 0; t < WL; ++t)
        w[t] = in[t];
      const long long sc = inverse ? -kk[b * 32 + j] : kk[b * 32 + i];
      store_norm(w, WL, -32LL * LF + sc, L, m, pl, idx, e);
    }
  }

  namespace
  {
    template <int LF>
    void launch_leaf(uint32_t *W, uint32_t *Xw, uint32_t *R, uint32_t *S,
                     int tiles, const Gram_Options &o, cudaStream_t s)
    {
      constexpr int WL = leaf_limbs(LF);
      // A tile's 32 steps are a chain of short dependent steps on one SM. With
      // few tiles (the Q factor's diagonal tiles: one), most SMs are idle:
      // spread each tile over a cluster of 8 (its updates split between them,
      // the pivots' products over two warps). The same bits as one block.
      constexpr int CB = 8;
      int sms = 0, dev = 0;
      if(o.fused_leaf && o.leaf_lookahead)
        {
          BF_CHECK(cudaGetDevice(&dev));
          BF_CHECK(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount,
                                          dev));
        }
      if(o.fused_leaf && o.leaf_lookahead && tiles * CB <= sms)
        BF_CHECK((launch_leaf_cluster<WL, LF, 32, 512, CB, 2>(W, Xw, nullptr,
                                                              tiles, s)));
      else if(o.fused_leaf && o.leaf_lookahead)
        leaf_chol_inv<WL, LF, 32, 512, true, true>
          <<<tiles, 512, 0, s>>>(W, Xw, nullptr);
      else if(o.fused_leaf)
        leaf_chol_inv<WL, LF, 32, 512, true, false>
          <<<tiles, 512, 0, s>>>(W, Xw, nullptr);
      else
        {
          chol_tiles<WL, LF, 32><<<tiles, 256, 0, s>>>(W, R);
          BF_CHECK(cudaGetLastError());
          trinv_tiles<WL, LF, 32><<<tiles, 256, 0, s>>>(W, R, Xw, S);
        }
      BF_CHECK(cudaGetLastError());
    }
  }

  // ---------------------------------------------------------------- helpers
  void mpf_transpose(const Mpf_Batch &A, Mpf_Batch &T, cudaStream_t s)
  {
    k_transpose<<<dim3(unsigned((A.cols + 15) / 16), unsigned((A.rows + 15) / 16),
                       unsigned(A.batch)),
                  TH, 0, s>>>(A.m, A.e, A.L, A.batch, A.rows, A.cols, A.pl(),
                              A.bs(), A.lda(), T.m, T.e);
    BF_CHECK(cudaGetLastError());
  }
  void mpf_sub_block(const Mpf_Batch &src, int64_t r0, int64_t c0,
                     Mpf_Batch &dst, bool insert, cudaStream_t s)
  {
    k_sub<<<nb(dst.entries()), TH, 0, s>>>(
      src.m, src.e, src.entries(), src.rows, src.cols, r0, c0, dst.m, dst.e,
      dst.entries(), dst.rows, dst.cols, src.L, src.batch, insert);
    BF_CHECK(cudaGetLastError());
  }
  void mpf_batch_add(const Mpf_Batch &A, const Mpf_Batch &B, int sgn,
                     const Mpf_Batch &C, cudaStream_t s, bool lower_only)
  {
    k_add<<<dim3(unsigned(A.cols), unsigned((A.rows + TH - 1) / TH),
                 unsigned(A.batch)),
            TH, 0, s>>>(A.m, A.e, Layout{A.pl(), A.bs(), A.lda()}, B.m, B.e,
                        Layout{B.pl(), B.bs(), B.lda()}, sgn, A.L, A.rows, C.m,
                        C.e, Layout{C.pl(), C.bs(), C.lda()}, lower_only);
    BF_CHECK(cudaGetLastError());
  }
  void mpf_unpack_symmetric(const Mpf_Batch &packed, Mpf_Batch &M,
                            cudaStream_t s)
  {
    k_unpack_symmetric<<<nb(M.entries()), TH, 0, s>>>(packed.m, packed.e, M.m,
                                                      M.e, int(M.rows), M.L);
    BF_CHECK(cudaGetLastError());
  }
  void mpf_zero(Mpf_Batch &A, cudaStream_t s)
  {
    BF_CHECK(cudaMemsetAsync(A.m, 0, size_t(A.L) * A.entries() * 4, s));
    k_zero_e<<<nb(A.entries()), TH, 0, s>>>(A.e, A.entries());
    BF_CHECK(cudaGetLastError());
  }

  // ---------------------------------------------------------------- class
  Block_Factor::Block_Factor(int n, int batch, int L, int digits,
                             Gram_Options options, cudaStream_t stream)
      : n_(n), batch_(batch), L_(L), D_(digits), opt_(options), stream_(stream)
  {
    if(n % 32 != 0)
      throw std::invalid_argument("Block_Factor: n % 32 != 0 (pad)");
    if(rounded_L(L) == 0)
      throw std::invalid_argument(
        "Block_Factor: L above the compiled sizes (rns/Limb_Sizes.hxx)");
    // sizes for the planner in gemm_for. The basis is the largest a product of
    // this shape can use; these margins give 132, 144, 264 and 60 at L = 28.
    {
      const Rns_Basis basis = Rns_Basis::for_products(D_, int64_t(1) << 16);
      plan_primes_ = double(basis.primes.size()) + 2;
      plan_padded_ = basis.num_padded;
      plan_crt_digits_ = basis.crt_digits_128();
      plan_limbs_ = basis.crt_digits / 4.0 + 2;
    }
    // options.workspace: the caller's, shared with other engines on this stream
    if(opt_.share_workspace && !opt_.workspace)
      {
        workspace_ = std::make_unique<Rns_Workspace>(stream_);
        opt_.workspace = workspace_.get();
      }
    BF_CHECK(cudaEventCreate(&ev0_));
    BF_CHECK(cudaEventCreate(&ev1_));
    BF_CHECK(cudaMallocHost(&h_tops_, 2 * sizeof(unsigned long long)));
  }

  Block_Factor::~Block_Factor()
  {
    if(h_tops_)
      cudaFreeHost(h_tops_);
    pool_flush();
    for(void *p : {(void *)leaf_W_, (void *)leaf_Xw_, (void *)leaf_S_,
                   (void *)leaf_R_, (void *)leaf_kk_})
      if(p)
        cudaFree(p);
    gemms_.clear();
    grams_.clear();
    cudaEventDestroy(ev0_);
    cudaEventDestroy(ev1_);
  }

  void Block_Factor::tic()
  {
    if(opt_.timing)
      BF_CHECK(cudaEventRecord(ev0_, stream_));
  }
  void Block_Factor::toc(const std::string &phase)
  {
    if(!opt_.timing)
      return;
    BF_CHECK(cudaEventRecord(ev1_, stream_));
    BF_CHECK(cudaEventSynchronize(ev1_));
    float ms = 0;
    BF_CHECK(cudaEventElapsedTime(&ms, ev0_, ev1_));
    ms_[phase] += ms;
  }

  namespace
  {
    // thrown by refined_panel, caught by factor(): the estimate passed the limit
    struct Correction_Needed
    {
    };

    // host time of a scope, added to *ms when ms != nullptr
    struct Host_Timer
    {
      double *ms;
      std::chrono::steady_clock::time_point t0;
      explicit Host_Timer(double *p)
          : ms(p), t0(std::chrono::steady_clock::now()) {}
      ~Host_Timer()
      {
        if(ms)
          *ms += std::chrono::duration<double, std::milli>(
                   std::chrono::steady_clock::now() - t0)
                   .count();
      }
    };
  }

  Mpf_Batch Block_Factor::alloc(int64_t rows, int64_t cols)
  {
    Host_Timer ht(opt_.timing ? &ms_["host alloc and free"] : nullptr);
    Mpf_Batch M;
    M.L = L_;
    M.batch = batch_;
    M.rows = rows;
    M.cols = cols;
    auto allocate = [&](void **p, size_t bytes) {
      auto error = malloc_async_retry(p, bytes, stream_);
      if(error == cudaErrorMemoryAllocation && !pool_.empty())
        {
          (void)cudaGetLastError();
          pool_flush();
          error = malloc_async_retry(p, bytes, stream_);
        }
      if(error == cudaErrorMemoryAllocation)
        {
          // No cached plan is borrowed across alloc(). Wait for all queued
          // products before releasing their buffers, then retry the temporary
          // allocation. Product creation already has a separate memory budget.
          (void)cudaGetLastError();
          check();
        }
      if(error == cudaErrorMemoryAllocation && opt_.workspace)
        {
          // products on the stream are done (check() above); they rebuild the
          // workspace when next used
          opt_.workspace->release();
          ++allocation_evictions_;
          error = malloc_async_retry(p, bytes, stream_);
        }
      while(error == cudaErrorMemoryAllocation
            && (!gemms_.empty() || !grams_.empty()))
        {
          if(!gemms_.empty())
            {
              auto big = gemms_.begin();
              for(auto it = gemms_.begin(); it != gemms_.end(); ++it)
                if(bytes_[it->first] > bytes_[big->first])
                  big = it;
              bytes_.erase(big->first);
              gemms_.erase(big);
            }
          else
            grams_.clear();
          ++allocation_evictions_;
          error = malloc_async_retry(p, bytes, stream_);
        }
      return error;
    };
    const size_t bm = size_t(L_) * M.entries() * 4, be = size_t(M.entries()) * 8;
    M.m = static_cast<int32_t *>(pool_get(bm));
    M.e = static_cast<int64_t *>(pool_get(be));
    if(!M.m)
      BF_CHECK(allocate(reinterpret_cast<void **>(&M.m), bm));
    if(!M.e)
      {
        auto error = allocate(reinterpret_cast<void **>(&M.e), be);
        if(error != cudaSuccess)
          {
            BF_CHECK(cudaFreeAsync(M.m, stream_));
            BF_CHECK(error);
          }
      }
    if(pool_active_)
      {
        live_[M.m] = bm;
        live_[M.e] = be;
      }
    return M;
  }

  void *Block_Factor::pool_get(size_t bytes)
  {
    if(!pool_active_)
      return nullptr;
    auto it = pool_.find(bytes);
    if(it == pool_.end())
      return nullptr;
    void *p = it->second;
    pool_.erase(it);
    return p;
  }

  void Block_Factor::pool_put(void *p, size_t bytes)
  {
    pool_.emplace(bytes, p);
  }

  void Block_Factor::pool_flush()
  {
    for(auto &kv : pool_)
      cudaFreeAsync(kv.second, stream_);
    pool_.clear();
  }
  void Block_Factor::release(Mpf_Batch &M)
  {
    Host_Timer ht(opt_.timing ? &ms_["host alloc and free"] : nullptr);
    if(pool_active_ && M.m)
      {
        live_.erase(M.m);
        live_.erase(M.e);
        pool_put(M.m, size_t(M.L) * M.entries() * 4);
        pool_put(M.e, size_t(M.entries()) * 8);
      }
    else
      {
        if(M.m)
          BF_CHECK(cudaFreeAsync(M.m, stream_));
        if(M.e)
          BF_CHECK(cudaFreeAsync(M.e, stream_));
      }
    M.m = nullptr;
    M.e = nullptr;
  }

  Mpf_Gemm &Block_Factor::gemm_for(int m, int n, int k, int digits)
  {
    auto key = std::make_tuple(m, n, k, digits, product_guard_);
    auto it = gemms_.find(key);
    if(it == gemms_.end())
      {
        Gram_Options o = opt_;
        if(product_guard_ > 0)
          o.crt_guard_bits = product_guard_;
        o.timing = opt_.profile_products || opt_.product_timing;
        // no host synchronization per product: checked at the end of
        // factor() and solve()
        o.defer_crt_check = true;
        // small products are latency-bound: all primes in one group (one
        // residue launch per operand, one batched GEMM, one reduction)
        if(double(batch_) * k * (m + std::min(n, 1024)) <= double(1 << 21))
          {
            o.prime_group = 256;
            o.max_entries_per_residue_batch = int64_t(1) << 16;
          }
        // device memory: choose the panel width and whether to cache the
        // first operand's residues so that the product's buffers (as
        // Rns_Gemm and Mpf_Gemm allocate them) take at most 60% of the free
        // memory; if they don't fit, free the other cached products first
        // (synchronize first: memory freed with cudaFreeAsync goes back to the
        // device only at a synchronization, and Rns_Gemm uses cudaMalloc)
        pool_flush();
        BF_CHECK(cudaStreamSynchronize(stream_));
        // A caller may retain an async allocation pool. Its unused reserve is
        // not available to cudaMalloc and otherwise looks like live memory to
        // the planner, causing avoidable eviction of reusable product plans.
        int device;
        cudaMemPool_t pool;
        BF_CHECK(cudaGetDevice(&device));
        BF_CHECK(cudaDeviceGetDefaultMemPool(&pool, device));
        BF_CHECK(cudaMemPoolTrimTo(pool, 0));
        const double r = plan_primes_, rp = plan_padded_, g = o.prime_group,
                     bm = double(batch_) * m;
        // residues of C: uint16 per prime, or with reduce_to_crt (groups of
        // at most 32 primes) the CRT rows (2 rp bytes) and a float
        const bool fused
          = o.reduce_to_crt && !o.fused_crt && o.prime_group <= 32;
        auto need = [&](int pn, bool ca) {
          const double crt = std::min(double(o.crt_batch), bm * pn);
          return 3.0 * g * batch_ * double(k) * pn   // RB
                 + 12.0 * g * bm * pn                  // int32 products
                 + (fused ? 2.0 * rp + 4 : 2.0 * r) * bm * pn // residues of C
                 + crt * ((fused ? 0 : 2 * rp) + 4 * plan_crt_digits_) // CRT buffers
                 + 4.0 * plan_limbs_ * bm * pn                 // exact panel
                 + (ca ? 3.0 * r * bm * k : 3.0 * g * bm * k); // residues of A
        };
        bool cache_a = o.cache_a;
        // SDPB_GPU_PANEL: the widest column panel (default 512: no bit changes
        // on five real dumps and 1.2-18 GB saved, at most 1.7% time)
        const char *pf = getenv("SDPB_GPU_PANEL");
        const int widest = pf ? atoi(pf) : 512;
        int panel = std::min(n, widest);
        for(int pass = 0; pass < 2; ++pass)
          {
            size_t free_b = 0, total_b = 0;
            BF_CHECK(cudaMemGetInfo(&free_b, &total_b));
            // fraction of the free memory one product may plan for
            // (SDPB_GPU_BUDGET, default 0.7: on the real nmax14 blocks 0.6
            // left the residue cache off and cost 1.6x in P = X B; with all 36
            // nmax18 blocks at once 0.8 ran out of memory)
            const char *bf = getenv("SDPB_GPU_BUDGET");
            const double budget
              = (bf ? atof(bf) : 0.7) * double(free_b)
                + (opt_.workspace ? double(opt_.workspace->bytes()) : 0.0);
            cache_a = o.cache_a;
            panel = std::min(n, widest);
            while(need(panel, cache_a) > budget && panel > 128)
              panel /= 2;
            if(need(panel, cache_a) > budget && cache_a)
              {
                cache_a = false;
                panel = std::min(n, widest);
                while(need(panel, cache_a) > budget && panel > 128)
                  panel /= 2;
              }
            if(getenv("SDPB_GPU_VERBOSE"))
              printf("  [Block_Factor] product m=%d n=%d k=%d batch=%d: panel "
                     "%d, cache_a %d, "
                     "buffers %.2f GB, free %.2f GB, %zu cached products\n",
                     m, n, k, batch_, panel, int(cache_a),
                     need(panel, cache_a) / 1e9, free_b / 1e9, gemms_.size());
            if(need(panel, cache_a) <= budget || gemms_.empty() || opt_.workspace)
              break;
            // free the largest cached products until this one fits
            check();
            double freed = 0;
            while(!gemms_.empty() && need(panel, cache_a) > budget + freed)
              {
                auto big = gemms_.begin();
                for(auto q = gemms_.begin(); q != gemms_.end(); ++q)
                  if(bytes_[q->first] > bytes_[big->first])
                    big = q;
                freed += bytes_[big->first];
                bytes_.erase(big->first);
                gemms_.erase(big);
              }
            BF_CHECK(cudaStreamSynchronize(stream_));
          }
        bytes_[key] = need(panel, cache_a);
        o.cache_a = cache_a;
        it = gemms_
               .emplace(key, std::make_unique<Mpf_Gemm>(
                               m, n, k, batch_, L_, digits, o, panel, stream_))
               .first;
      }
    return *it->second;
  }

  // C = op(U) op(V) via Mpf_Gemm's A'^T B' with A' = op(U)^T, B' = op(V)
  void Block_Factor::mm(const Mpf_Batch &U, bool tU, const Mpf_Batch &V,
                        bool tV, Mpf_Batch &C, int digits, int triangles)
  {
    if(digits == 0)
      digits = D_;
    const int64_t m = tU ? U.cols : U.rows, n = tV ? V.rows : V.cols;
    Mpf_Batch Ap = U, Bp = V;
    bool freeA = false, freeB = false;
    const bool same = triangles & Product_Same_Operands;
    if(same && (tU || !tV || U.m != V.m))
      throw std::invalid_argument("Block_Factor::mm: same operands are U U^T");
    if(!tU)
      {
        Ap = transposed(U);
        freeA = true;
      }
    if(same)
      Bp = Ap;
    else if(tV)
      {
        Bp = transposed(V);
        freeB = true;
      }
    if(!C.m)
      C = alloc(m, n);
    product(Ap, Bp, C, digits, triangles);
    if(freeA)
      release(Ap);
    if(freeB)
      release(Bp);
  }

  Mpf_Batch Block_Factor::transposed(const Mpf_Batch &M)
  {
    Mpf_Batch T = alloc(M.cols, M.rows);
    tic();
    mpf_transpose(M, T, stream_);
    toc("transpose");
    return T;
  }

  void Block_Factor::product(const Mpf_Batch &Ap, const Mpf_Batch &Bp,
                             const Mpf_Batch &C, int digits, int triangles)
  {
    if(digits == 0)
      digits = D_;
    const int64_t m = Ap.cols, k = Ap.rows, n = Bp.cols;
    tic();
    auto &g = gemm_for(int(m), int(n), int(k), digits);
    std::map<std::string, double> before, before2;
    if(opt_.profile_products)
      {
        before = g.timings();
        before2 = g.gemm().timings();
      }
    const int structure
      = triangles & (Product_Same_Operands | Product_Lower_Only | Product_Negate);
    if(C.ld)
      g.set_output_layout(C.pl(), C.bs(), C.lda());
    g.multiply(Ap.view(), Bp.view(), C.m, C.e,
               (skip_triangular_zeros_ ? triangles & 7 : 0) | structure);
    const std::string shape = "k=" + std::to_string(k) + " m=" + std::to_string(m)
                              + " n=" + std::to_string(n)
                              + " D=" + std::to_string(digits);
    toc("role/" + role_ + "/" + shape);
    if(opt_.timing)
      ms_["count/" + role_ + "/" + shape] += 1;
    if(opt_.profile_products)
      {
        for(const auto &kv : g.timings())
          ms_["kernel/" + role_ + "/" + kv.first] += kv.second - before[kv.first];
        for(const auto &kv : g.gemm().timings())
          ms_["kernel/" + role_ + "/" + kv.first] += kv.second - before2[kv.first];
      }
  }

  void Block_Factor::mm_flat(const Mpf_Batch &U, const Mpf_Batch &V, int32_t *d_m,
                             int64_t *d_e)
  {
    tic();
    gemm_for(int(U.cols), int(V.cols), int(U.rows), D_)
      .multiply(U.view(), V.view(), d_m, d_e, 0, true);
    toc(std::string("flat product"));
  }

  void Block_Factor::solve_flat(const Mpf_Batch &Xt, const Mpf_Batch &B,
                                int32_t *d_m, int64_t *d_e, int guard)
  {
    role_ = "solve P=X B";
    product_guard_ = guard;
    structured_product(Xt, B, d_m, d_e, true);
    product_guard_ = 0;
  }

  void Block_Factor::collect_product_timings(
    std::map<std::string, double> &ms) const
  {
    for(const auto &g : gemms_)
      {
        for(const auto &kv : g.second->timings())
          ms[kv.first] += kv.second;
        for(const auto &kv : g.second->gemm().timings())
          ms[kv.first] += kv.second;
      }
  }

  void Block_Factor::leaf(const Mpf_Batch &A, const Mpf_Batch &Lf,
                          const Mpf_Batch &X)
  {
    // the compiled size at or above L: more fractional bits than asked for if
    // L is not one of them (see rns/Limb_Sizes.hxx)
    const int LF = rounded_L(L_), WL = leaf_limbs(LF);
    const int tiles = A.batch;
    const size_t wb = size_t(tiles) * 1024 * WL * 4;
    if(!leaf_W_)
      {
        BF_CHECK(cudaStreamSynchronize(stream_));
        BF_CHECK(cudaMalloc(&leaf_W_, wb));
        BF_CHECK(cudaMalloc(&leaf_Xw_, wb));
        if(!opt_.fused_leaf)
          {
            BF_CHECK(cudaMalloc(&leaf_S_, wb));
            BF_CHECK(cudaMalloc(&leaf_R_, size_t(tiles) * 32 * WL * 4));
          }
        BF_CHECK(cudaMalloc(&leaf_kk_, size_t(tiles) * 32 * 8));
      }
    uint32_t *W = leaf_W_, *R = leaf_R_, *Xw = leaf_Xw_, *S = leaf_S_;
    int64_t *kk = leaf_kk_;
    tic();
    k_leaf_in<<<nb(int64_t(tiles) * 1024), TH, 0, stream_>>>(
      A.m, A.e, L_, tiles, WL, LF, A.pl(), A.bs(), A.lda(), W, kk);
    BF_CHECK(cudaGetLastError());
    toc("leaf: floats to fixed point");
    tic();
#define BF_LEAF(LT, ...)                                                      \
  case LT:                                                                    \
    launch_leaf<LT>(W, Xw, R, S, tiles, opt_, stream_);                       \
    break;
    switch(LF)
      {
        SDPB_GPU_EACH_L(BF_LEAF)
      default:
        throw std::logic_error("Block_Factor::leaf: not a compiled size");
      }
#undef BF_LEAF
    toc("leaf: Cholesky and inverse");
    tic();
    k_leaf_out<<<nb(int64_t(tiles) * 1024), TH, 0, stream_>>>(
      W, WL, LF, kk, tiles, false, L_, Lf.pl(), Lf.bs(), Lf.lda(), Lf.m, Lf.e);
    k_leaf_out<<<nb(int64_t(tiles) * 1024), TH, 0, stream_>>>(
      Xw, WL, LF, kk, tiles, true, L_, X.pl(), X.bs(), X.lda(), X.m, X.e);
    BF_CHECK(cudaGetLastError());
    toc("leaf: fixed point to floats");
    if(corrupt_leaf_limbs_ > 0)
      {
        // block 0 of the tile, limb planes t < corrupt_leaf_limbs_
        BF_CHECK(cudaStreamSynchronize(stream_));
        const std::vector<int32_t> none(32, 0);
        for(int t = 0; t < corrupt_leaf_limbs_; ++t)
          for(int j = 0; j < 32; ++j)
            BF_CHECK(cudaMemcpy(X.m + int64_t(t) * X.pl() + j * X.lda(), none.data(),
                                32 * 4, cudaMemcpyHostToDevice));
        printf("CORRUPTED one leaf: low %d of %d limbs of X, block 0\n",
               corrupt_leaf_limbs_, L_);
        corrupt_leaf_limbs_ = 0;
      }
  }

  void Block_Factor::refined_panel(const Mpf_Batch &B, const Mpf_Batch &Lf,
                                   const Mpf_Batch &X, const Mpf_Batch &Z,
                                   int refine, int cdigits)
  {
    role_ = "panel Z=A21 X11^T";
    // X11^T is used twice when the panel is corrected
    Mpf_Batch Xt = transposed(X), Bt = transposed(B);
    product(Bt, Xt, Z, 0, 4);
    release(Bt);
    if(log_panels_)
      {
        log_panel("A21", B);
        log_panel("X11", X);
        log_panel("Z", Z);
      }
    if(X.cols < refine_min_ || (refine_max_ && X.cols > refine_max_))
      {
        if(correction_limit_ == 0)
          refine = 0;
      }
    if(refine && correction_limit_ < 0)
      {
        tic();
        long long ta, tb;
        max_tops(B, X, ta, tb);
        int bits_k = 0;
        for(int64_t k = X.cols - 1; k > 0; k >>= 1)
          ++bits_k;
        const long long estimate
          = (ta == LLONG_MIN || tb == LLONG_MIN)
              ? LLONG_MIN
              : bits_k + 6 + ta + tb - 8LL * D_;
        toc("correction: estimate");
        if(log_panels_)
          printf("PANELDEC n1=%ld n2=%ld estimate %lld limit %d: %s\n",
                 long(X.cols), long(B.rows), estimate, correction_limit_,
                 estimate > correction_limit_ ? "restart" : "skip");
        if(estimate > correction_limit_)
          {
            release(Xt);
            throw Correction_Needed{};
          }
        if(X.cols < refine_min_ || (refine_max_ && X.cols > refine_max_)
           || (!refine_min_ && !refine_max_))
          {
            refine = 0;
            ++panels_skipped_;
          }
      }
    if(!refine && measure_residual_)
      {
        Mpf_Batch ZL, R = alloc(B.rows, B.cols);
        role_ = "diagnostic";
        mm(Z, false, Lf, true, ZL, 0, 4);
        mpf_batch_add(B, ZL, -1, R, stream_);
        log_panel("R", R);
        release(ZL);
        release(R);
      }
    for(int it = 0; it < refine; ++it)
      {
        Mpf_Batch ZL, R = alloc(B.rows, B.cols), C;
        role_ = "correction ZL=Z L11^T";
        mm(Z, false, Lf, true, ZL, 0, 4);
        tic();
        mpf_batch_add(B, ZL, -1, R, stream_);
        toc("correction: add");
        tic();
        const int digits = cdigits < 0 ? correction_digits(R, X) : cdigits;
        toc("correction: digits");
        role_ = "correction C=R X11^T";
        Mpf_Batch Rt = transposed(R);
        C = alloc(B.rows, B.cols);
        product(Rt, Xt, C, digits, 4);
        release(Rt);
        tic();
        mpf_batch_add(Z, C, 1, Z, stream_);
        toc("correction: add");
        if(log_panels_)
          log_panel("R", R);
        release(ZL);
        release(R);
        release(C);
      }
    release(Xt);
  }

  // diagnostic: log2 of the largest entry of M, per block (exponent + 32 L - 2)
  void Block_Factor::log_panel(const char *what, const Mpf_Batch &M)
  {
    unsigned long long *d;
    std::vector<unsigned long long> h(M.batch);
    BF_CHECK(cudaMallocAsync(&d, M.batch * 8, stream_));
    BF_CHECK(cudaMemsetAsync(d, 0, M.batch * 8, stream_));
    k_block_max_exp<<<nb(M.entries()), TH, 0, stream_>>>(
      M.e, M.rows, M.cols, M.batch, M.bs(), M.lda(), d);
    BF_CHECK(cudaGetLastError());
    BF_CHECK(cudaMemcpyAsync(h.data(), d, M.batch * 8, cudaMemcpyDeviceToHost,
                             stream_));
    BF_CHECK(cudaStreamSynchronize(stream_));
    BF_CHECK(cudaFreeAsync(d, stream_));
    printf("PANEL %s rows=%ld cols=%ld :", what, long(M.rows), long(M.cols));
    for(unsigned long long v : h)
      {
        const long long t = (long long)(v ^ 0x8000000000000000ULL);
        printf(" %lld", v == 0 ? -1000000LL : t + 32 * L_ - 2);
      }
    printf("\n");
  }

  void Block_Factor::symmetric_product(const Mpf_Batch &A, Mpf_Batch &C)
  {
    const int n = int(A.rows), k = int(A.cols);
    // alloc() may evict the Gram cache on memory pressure. Allocate every
    // temporary before borrowing a plan so eviction cannot invalidate it.
    auto At = alloc(k, n);
    const int64_t packed = int64_t(n) * (n + 1) / 2;
    auto P = alloc(packed, 1);
    if(!C.m)
      C = alloc(n, n);
    auto key = std::make_pair(n, k);
    auto it = grams_.find(key);
    if(it == grams_.end())
      {
        BF_CHECK(cudaStreamSynchronize(stream_));
        int device;
        cudaMemPool_t pool;
        BF_CHECK(cudaGetDevice(&device));
        BF_CHECK(cudaDeviceGetDefaultMemPool(&pool, device));
        BF_CHECK(cudaMemPoolTrimTo(pool, 0));
        Gram_Options o = opt_;
        o.timing = false;
        it = grams_
               .emplace(key,
                        std::make_unique<Mpf_Gram>(n, L_, D_, k, o, stream_))
               .first;
      }
    mpf_transpose(A, At, stream_);
    it->second->scan(At.view());
    it->second->add(At.view());
    it->second->finish(P.m, P.e);
    k_unpack_symmetric<<<nb(int64_t(n) * n), TH, 0, stream_>>>(P.m, P.e, C.m,
                                                               C.e, n, L_);
    BF_CHECK(cudaGetLastError());
    release(P);
    release(At);
  }

  // (Lf, X) of A (n x n): SDPviBe's chol_inv recursion, in place in Lf and X
  // (zero above the diagonal on entry); A's parts are read in place too
  void Block_Factor::rec(const Mpf_Batch &A, const Mpf_Batch &Lf,
                         const Mpf_Batch &X, int refine, int min_n, int cdigits,
                         int gram_min)
  {
    const int64_t n = A.rows;
    if(n == 32)
      {
        leaf(A, Lf, X);
        return;
      }
    const int64_t n1 = (n / 2 + 31) / 32 * 32, n2 = n - n1;
    const Mpf_Batch A21 = A.block(n1, 0, n2, n1), A22 = A.block(n1, n1, n2, n2);
    const Mpf_Batch L11 = Lf.block(0, 0, n1, n1), L21 = Lf.block(n1, 0, n2, n1),
                    L22 = Lf.block(n1, n1, n2, n2);
    const Mpf_Batch X11 = X.block(0, 0, n1, n1), X21 = X.block(n1, 0, n2, n1),
                    X22 = X.block(n1, n1, n2, n2);
    rec(A.block(0, 0, n1, n1), L11, X11, refine, min_n, cdigits, gram_min);
    refined_panel(A21, L11, X11, L21, refine, cdigits);
    role_ = "update W=L21 L21^T";
    Mpf_Batch L21t = transposed(L21); // for W and T
    Mpf_Batch Wm, T;
    tic();
    if(gram_min && n2 >= gram_min)
      {
        symmetric_product(L21, Wm);
        toc("role/" + role_ + "/packed");
      }
    else
      {
        Wm = alloc(n2, n2);
        product(L21t, L21t, Wm, 0,
                lower_update_ ? Product_Same_Operands | Product_Lower_Only : 0); // L21 L21^T
      }
    Mpf_Batch Sm = alloc(n2, n2);
    tic();
    // S = A22 - L21 L21^T. With lower_update, entries above the diagonal of
    // Sm are not written, and nothing below reads them.
    mpf_batch_add(A22, Wm, -1, Sm, stream_, lower_update_);
    toc("add: Schur complement");
    release(Wm);
    // L21 X11, straight after L21 L21^T: the same residues of L21^T
    role_ = "inverse T=L21 X11";
    T = alloc(n2, n1);
    if(reuse_residues_ && !(gram_min && n2 >= gram_min))
      {
        auto w = gemms_.find(std::make_tuple(int(n2), int(n2), int(n1), D_, product_guard_));
        if(w != gemms_.end())
          {
            auto &t = gemm_for(int(n2), int(n1), int(n1), D_);
            // gemm_for may have evicted the update's product
            w = gemms_.find(std::make_tuple(int(n2), int(n2), int(n1), D_, product_guard_));
            if(w != gemms_.end() && w->second.get() != &t)
              t.gemm().borrow_a_residues(w->second->gemm());
          }
      }
    product(L21t, X11, T, 0, 2);
    release(L21t);
    rec(Sm, L22, X22, refine, min_n, cdigits, gram_min);
    release(Sm);
    role_ = "inverse X21=X22 T";
    // X21 = -X22 L21 X11 (negated in the rounding)
    Mpf_Batch X22t = transposed(X22);
    product(X22t, T, X21, 0, 1 | Product_Negate);
    release(X22t);
    release(T);
  }

  // Congruence-scaled inputs have diagonal in [1/4,1), hence every exact
  // Cholesky row has norm < 1. Budget the absolute error of the SMALL correction
  // below 2^-(32 L + 4), 2^-900 at L = 28: k*64*2^(-8D)*max|R|*max|X| <= that.
  // The full-precision residual is untouched. Cap D at the available precision;
  // reaching that cap does not certify arbitrary ill-conditioned inputs.
  void Block_Factor::max_tops(const Mpf_Batch &A, const Mpf_Batch &B,
                              long long &ta, long long &tb)
  {
    unsigned long long *d, *h = h_tops_;
    BF_CHECK(cudaMallocAsync(&d, 16, stream_));
    BF_CHECK(cudaMemsetAsync(d, 0, 16, stream_));
    k_max_exp<<<256, 256, 0, stream_>>>(A.e, A.rows, A.cols, A.batch, A.bs(),
                                        A.lda(), d);
    k_max_exp<<<256, 256, 0, stream_>>>(B.e, B.rows, B.cols, B.batch, B.bs(),
                                        B.lda(), d + 1);
    BF_CHECK(cudaGetLastError());
    BF_CHECK(cudaMemcpyAsync(h, d, 16, cudaMemcpyDeviceToHost, stream_));
    BF_CHECK(cudaStreamSynchronize(stream_));
    BF_CHECK(cudaFreeAsync(d, stream_));
    const auto top = [&](unsigned long long v) {
      const long long e = (long long)(v ^ 0x8000000000000000ULL);
      return e == LLONG_MIN ? e : e + 32LL * L_ - 2;
    };
    ta = top(h[0]);
    tb = top(h[1]);
  }

  int Block_Factor::correction_digits(const Mpf_Batch &R, const Mpf_Batch &X)
  {
    unsigned long long *d, *h = h_tops_;
    BF_CHECK(cudaMallocAsync(&d, 16, stream_));
    BF_CHECK(cudaMemsetAsync(d, 0, 16, stream_));
    k_max_exp<<<256, 256, 0, stream_>>>(R.e, R.rows, R.cols, R.batch, R.bs(),
                                        R.lda(), d);
    k_max_exp<<<256, 256, 0, stream_>>>(X.e, X.rows, X.cols, X.batch, X.bs(),
                                        X.lda(), d + 1);
    BF_CHECK(cudaGetLastError());
    BF_CHECK(cudaMemcpyAsync(h, d, 16, cudaMemcpyDeviceToHost, stream_));
    BF_CHECK(cudaStreamSynchronize(stream_));
    BF_CHECK(cudaFreeAsync(d, stream_));
    long long er = (long long)(h[0] ^ 0x8000000000000000ULL);
    long long ex = (long long)(h[1] ^ 0x8000000000000000ULL);
    int bits_k = 0;
    for(int64_t k = R.cols - 1; k > 0; k >>= 1)
      ++bits_k;
    long long bits = er == LLONG_MIN || ex == LLONG_MIN
                       ? 0
                       : 32 * L_ + 4 + 6 + bits_k + er + ex + 2 * (32 * L_ - 2);
    // The INT8 layout requires a multiple of four base-256 digits. Round up
    // (never down), preserving the error budget.
    int digits
      = int(std::max(8LL, std::min((long long)D_, 4 * ((bits + 31) / 32))));
    if(getenv("SDPB_GPU_CORRECTION_VERBOSE"))
      printf("  correction %ld x %ld: digits %d, max exponents %lld %lld\n",
             long(R.rows), long(R.cols), digits, er + 32 * L_ - 2,
             ex + 32 * L_ - 2);
    return digits;
  }

  void Block_Factor::check()
  {
    for(auto &g : gemms_)
      g.second->gemm().check();
  }

  void Block_Factor::factor(const Mpf_Batch &S, Mpf_Batch &Lf, Mpf_Batch &X,
                            Factor_Options options)
  {
    // n_ is a default only: one object per batch size can serve every block
    // size, so that its cached products are shared
    if(S.rows % 32 != 0 || S.cols != S.rows || S.batch != batch_)
      throw std::invalid_argument("Block_Factor::factor: shape");
    const int64_t n = S.rows;
    skip_triangular_zeros_ = options.skip_triangular_zeros;
    lower_update_ = options.lower_update;
    reuse_residues_ = options.reuse_residues;
    log_panels_ = options.log_panels;
    measure_residual_ = options.measure_residual;
    structured_solve_ = options.structured_solve;
    correction_limit_ = options.correction_limit;
    refine_min_ = options.refine_min_n;
    refine_max_ = options.refine_max_n;
    panels_skipped_ = 0;
    corrupt_leaf_limbs_ = options.corrupt_leaf_limbs;
    if(options.correction_limit > 0
       || (options.correction_limit < 0 && !options.equilibrate))
      throw std::invalid_argument(
        "correction_limit: negative log2, with global equilibration");
    if(options.correction_digits < 0 && !options.equilibrate)
      throw std::invalid_argument(
        "adaptive correction requires global equilibration");
    if(options.panel_refine < 0)
      throw std::invalid_argument("negative refinement count");
    if(options.symmetric_update_min < 0
       || (options.symmetric_update_min && batch_ != 1))
      throw std::invalid_argument("experimental symmetric update requires "
                                  "batch 1 and nonnegative threshold");
    if(options.correction_digits > D_
       || (options.correction_digits > 0 && options.correction_digits % 4))
      throw std::invalid_argument(
        "correction digits must be a multiple of four <= D");
    pool_active_ = true;
    product_guard_ = options.crt_guard;
    tic();
    mpf_zero(Lf, stream_);
    mpf_zero(X, stream_);
    toc("copy: zero");
    if(options.equilibrate)
      {
        Mpf_Batch A = S;
        int64_t *scale;
        BF_CHECK(cudaMallocAsync(&A.e, S.entries() * 8, stream_));
        BF_CHECK(cudaMallocAsync(&scale, int64_t(batch_) * n * 8, stream_));
        tic();
        k_equilibrate<<<nb(S.entries()), TH, 0, stream_>>>(S.e, A.e, scale, n,
                                                           batch_, L_);
        BF_CHECK(cudaGetLastError());
        toc("scale");
        const auto factor_scaled = [&] {
          rec(A, Lf, X, options.panel_refine, options.refine_min_n,
              options.correction_digits, options.symmetric_update_min);
        };
        if(corrects_always_.count(S.rows))
          {
            correction_limit_ = 0;
            refine_min_ = refine_max_ = 0;
          }
        try
          {
            factor_scaled();
          }
        catch(const Correction_Needed &)
          {
            // this matrix needs the correction: start over with every panel
            // corrected, now and from now on, for this shape
            ++correction_restarts_;
            corrects_always_.insert(S.rows);
            correction_limit_ = 0;
            refine_min_ = refine_max_ = 0;
            panels_skipped_ = 0;
            for(const auto &kv : live_)
              pool_put(kv.first, kv.second);
            live_.clear();
            factor_scaled();
          }
        tic();
        k_unscale<<<nb(S.entries()), TH, 0, stream_>>>(Lf.e, X.e, scale, n,
                                                       batch_);
        BF_CHECK(cudaGetLastError());
        toc("scale");
        BF_CHECK(cudaFreeAsync(A.e, stream_));
        BF_CHECK(cudaFreeAsync(scale, stream_));
      }
    else
      rec(S, Lf, X, options.panel_refine, options.refine_min_n,
          options.correction_digits, options.symmetric_update_min);
    pool_active_ = false;
    product_guard_ = 0;
    live_.clear();
    pool_flush();
    check();
  }

  // P = X B when X is lower triangular: columns of B with the same nonzero
  // rows (in units of 16 rows, over all blocks) form a group; the group's
  // product runs over those rows only, and the rows of P above the first one
  // are zero. Most of B is exact zeros in SDPB: the rows of a block with
  // several (r, s) pairs come in segments, and a column is nonzero on few
  // segments (zero entries of P are 36% at nmax14 and 18).
  void Block_Factor::structured_product(const Mpf_Batch &Xt, const Mpf_Batch &B,
                                        int32_t *d_m, int64_t *d_e, bool flat)
  {
    const int64_t buckets = (B.rows + 15) / 16;
    tic();
    uint8_t *d;
    std::vector<uint8_t> h(size_t(buckets) * B.cols);
    BF_CHECK(cudaMallocAsync(&d, h.size(), stream_));
    BF_CHECK(cudaMemsetAsync(d, 0, h.size(), stream_));
    k_column_rows<<<dim3(unsigned(B.cols), unsigned((B.rows + TH - 1) / TH),
                         unsigned(B.batch)),
                    TH, 0, stream_>>>(B.e, B.rows, B.cols, buckets, d);
    BF_CHECK(cudaGetLastError());
    BF_CHECK(cudaMemcpyAsync(h.data(), d, h.size(), cudaMemcpyDeviceToHost, stream_));
    BF_CHECK(cudaStreamSynchronize(stream_));
    BF_CHECK(cudaFreeAsync(d, stream_));
    // columns by the hull of their nonzero rows, in units of 16 rows
    struct Hull
    {
      int first, last; // rows first..last-1 of B, rows first.. of P
      std::vector<int> cols;
    };
    std::map<std::pair<int, int>, std::vector<int>> by_hull;
    for(int64_t j = 0; j < B.cols; ++j)
      {
        int first = -1, last = -1;
        for(int64_t q = 0; q < buckets; ++q)
          if(h[j * buckets + q])
            {
              if(first < 0)
                first = int(q);
              last = int(q) + 1;
            }
        if(first >= 0)
          by_hull[{first * 16, last * 16}].push_back(int(j));
      }
    std::vector<Hull> hulls;
    for(auto &kv : by_hull)
      hulls.push_back({kv.first.first, kv.first.second, std::move(kv.second)});
    // Merge hulls while that lowers the estimated time (in ms;
    // fit on real nmax14 blocks): a panel costs launches, the outputs
    // cost conversions and memory, the rows of B cost INT8 work and residues.
    const auto &basis = gemm_for(int(Xt.cols), int(B.cols), int(Xt.rows), D_).gemm();
    const double r = double(basis.basis().primes.size());
    const int np = basis.panel_width();
    const auto cost = [&](int first, int last, size_t cols) {
      const double panels = std::ceil(double(cols) / np), bn = double(batch_);
      const double groups = std::ceil(r / opt_.prime_group);
      const double launch = 0.02 + 1.2e-4 * 3 * opt_.prime_group * bn;
      const double rows = double(Xt.cols - first), inner = double(last - first);
      return panels * (groups * launch + 0.5)
             + bn * rows * cols * 2.7e-6
             + bn * rows * cols * inner * 6 * r / 2.3e12
             + bn * inner * cols * 0.5e-6;
    };
    while(hulls.size() > 1)
      {
        double best = 0;
        size_t a = 0, b = 0;
        for(size_t u = 0; u < hulls.size(); ++u)
          for(size_t v = u + 1; v < hulls.size(); ++v)
            {
              const double gain
                = cost(hulls[u].first, hulls[u].last, hulls[u].cols.size())
                  + cost(hulls[v].first, hulls[v].last, hulls[v].cols.size())
                  - cost(std::min(hulls[u].first, hulls[v].first),
                         std::max(hulls[u].last, hulls[v].last),
                         hulls[u].cols.size() + hulls[v].cols.size());
              if(gain > best)
                {
                  best = gain;
                  a = u;
                  b = v;
                }
            }
        if(best <= 0)
          break;
        hulls[a].first = std::min(hulls[a].first, hulls[b].first);
        hulls[a].last = std::max(hulls[a].last, hulls[b].last);
        hulls[a].cols.insert(hulls[a].cols.end(), hulls[b].cols.begin(),
                             hulls[b].cols.end());
        hulls.erase(hulls.begin() + b);
      }
    std::vector<Mpf_Gemm::Column_Group> groups;
    for(auto &u : hulls)
      {
        Mpf_Gemm::Column_Group g;
        g.cols = std::move(u.cols);
        g.first = u.first;
        g.last = u.last;
        groups.push_back(std::move(g));
      }
    toc("solve: column groups");
    if(opt_.timing)
      ms_["count/column groups"] += groups.size();
    // the zeros of P (written into the planes, whichever the layout)
    tic();
    {
      Mpf_Batch Z;
      Z.m = d_m;
      Z.e = d_e;
      Z.L = L_;
      Z.batch = batch_;
      Z.rows = Xt.cols;
      Z.cols = B.cols;
      mpf_zero(Z, stream_);
    }
    toc("solve: zero");
    tic();
    auto &g = gemm_for(int(Xt.cols), int(B.cols), int(Xt.rows), D_);
    std::map<std::string, double> before, before2;
    if(opt_.profile_products)
      {
        before = g.timings();
        before2 = g.gemm().timings();
      }
    g.multiply_groups(Xt.view(), B.view(), groups, d_m, d_e, flat);
    toc("role/" + role_ + "/k=" + std::to_string(Xt.rows) + " groups");
    if(opt_.timing)
      ms_["count/" + role_ + "/groups"] += 1;
    if(opt_.profile_products)
      {
        for(const auto &kv : g.timings())
          ms_["kernel/" + role_ + "/" + kv.first] += kv.second - before[kv.first];
        for(const auto &kv : g.gemm().timings())
          ms_["kernel/" + role_ + "/" + kv.first] += kv.second - before2[kv.first];
      }
  }

  void Block_Factor::solve(const Mpf_Batch &Lf, const Mpf_Batch &X,
                           const Mpf_Batch &B, Mpf_Batch &P, int refine)
  {
    role_ = "solve P=X B";
    if(structured_solve_)
      {
        Mpf_Batch Xt = transposed(X);
        if(!P.m)
          P = alloc(X.rows, B.cols);
        structured_product(Xt, B, P.m, P.e, false);
        release(Xt);
      }
    else
      mm(X, false, B, false, P, 0, 1);
    for(int it = 0; it < refine; ++it)
      {
        Mpf_Batch LP, Rm = alloc(B.rows, B.cols), D;
        mm(Lf, false, P, false, LP);
        mpf_batch_add(B, LP, -1, Rm, stream_); // R = B - L P
        release(LP);
        mm(X, false, Rm, false, D);
        mpf_batch_add(P, D, 1, P, stream_); // P += X R
        release(Rm);
        release(D);
      }
    check();
  }

  // ---------------------------------------------------------------- Q_Factor
  namespace
  {
    // s_i = (e(Q_ii) + 32 L - 1) >> 1, as k_equilibrate: (D Q D)_ii in [1/4, 1)
    __global__ void k_qf_scales(const int64_t *e, int64_t ld, int64_t n, int L,
                                int64_t *s)
    {
      const int64_t i = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      if(i < n)
        s[i] = (e[i * ld + i] + 32LL * L - 1) >> 1;
    }
    // dst (rows x cols, packed) = the view src scaled: exponent - s[r0 + i] - s[c0 + j]
    __global__ void k_qf_scaled_copy(const int32_t *sm, const int64_t *se,
                                     int64_t ld, int64_t spl, int64_t rows,
                                     int64_t cols, int L, const int64_t *s,
                                     int64_t r0, int64_t c0, int32_t *dm,
                                     int64_t *de)
    {
      const int64_t q = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      const int64_t n = rows * cols;
      if(q >= n)
        return;
      const int64_t i = q % rows, j = q / rows, src = j * ld + i;
      const int64_t e = se[src];
      de[q] = e == MPF_EZ ? MPF_EZ : e - s[r0 + i] - s[c0 + j];
      for(int t = 0; t < L; ++t)
        dm[int64_t(t) * n + q] = sm[int64_t(t) * spl + src];
    }
    // exponents of rows r0.. of a packed (rows x cols) matrix: e += sgn s[r0 + i]
    __global__ void k_qf_scale_rows(int64_t *e, const int64_t *s, int64_t rows,
                                    int64_t cols, int64_t r0, int sgn)
    {
      const int64_t q = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      if(q >= rows * cols || e[q] == MPF_EZ)
        return;
      e[q] += sgn * s[r0 + q % rows];
    }
    // flag if an entry of a packed matrix may be >= 2^limit (e + bit length
    // + 1 > limit + 1: the bit length of a negative mantissa may read one less)
    __global__ void k_qf_bound(const int32_t *m, const int64_t *e, int64_t n,
                               int L, int64_t limit, int *flag)
    {
      const int64_t q = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      if(q >= n || e[q] == MPF_EZ)
        return;
      const uint32_t ext = m[int64_t(L - 1) * n + q] < 0 ? 0xffffffffu : 0u;
      int bl = 0;
      for(int t = L - 1; t >= 0; --t)
        {
          const uint32_t w = uint32_t(m[int64_t(t) * n + q]) ^ ext;
          if(w)
            {
              bl = 32 * t + 32 - __clz(w);
              break;
            }
        }
      if(e[q] + bl > limit)
        atomicOr(flag, 1);
    }
    // dst(r0 + i, c0 + j) = src(i, j), or src(j, i) if tr, exponent + s[row]
    __global__ void k_qf_put(const int32_t *sm, const int64_t *se, int64_t rows,
                             int64_t cols, bool tr, int L, const int64_t *s,
                             int64_t r0, int64_t c0, int32_t *dm, int64_t *de,
                             int64_t n)
    {
      const int64_t q = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      const int64_t ne = rows * cols;
      if(q >= ne)
        return;
      const int64_t i = q % rows, j = q / rows;
      const int64_t r = r0 + (tr ? j : i), c = c0 + (tr ? i : j), d = c * n + r;
      const int64_t e = se[q];
      de[d] = e == MPF_EZ ? MPF_EZ : e + s[r];
      for(int t = 0; t < L; ++t)
        dm[int64_t(t) * n * n + d] = sm[int64_t(t) * ne + q];
    }
    // out[r0 + i] = Lkk(i, i), exponent + s[r0 + i] (out: n x 1 packed)
    __global__ void k_qf_diag(const int32_t *lm, const int64_t *le, int64_t w,
                              int L, const int64_t *s, int64_t r0, int32_t *om,
                              int64_t *oe, int64_t n)
    {
      const int64_t i = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      if(i >= w)
        return;
      const int64_t q = i * w + i, e = le[q];
      oe[r0 + i] = e == MPF_EZ ? MPF_EZ : e + s[r0 + i];
      for(int t = 0; t < L; ++t)
        om[int64_t(t) * n + r0 + i] = lm[int64_t(t) * w * w + q];
    }
    __global__ void k_qf_fill(int64_t *p, int64_t n, int64_t v)
    {
      const int64_t i = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
      if(i < n)
        p[i] = v;
    }
  }

  struct Q_Factor::Impl
  {
    // a packed device matrix of batch 1, owned
    struct Dev
    {
      Mpf_Batch b;
      Dev() = default;
      Dev(int L, int64_t rows, int64_t cols)
      {
        b = Mpf_Batch{nullptr, nullptr, L, 1, rows, cols};
        BF_CHECK(malloc_async_retry(reinterpret_cast<void **>(&b.m),
                                    size_t(L) * rows * cols * 4, 0));
        BF_CHECK(malloc_async_retry(reinterpret_cast<void **>(&b.e),
                                    size_t(rows) * cols * 8, 0));
      }
      Dev(const Dev &) = delete;
      Dev &operator=(const Dev &) = delete;
      Dev(Dev &&o) noexcept : b(o.b) { o.b = {}; }
      Dev &operator=(Dev &&o) noexcept
      {
        if(this != &o)
          {
            clear();
            b = o.b;
            o.b = {};
          }
        return *this;
      }
      ~Dev() { clear(); }
      void clear()
      {
        if(b.m)
          cudaFreeAsync(b.m, 0);
        if(b.e)
          cudaFreeAsync(b.e, 0);
        b = {};
      }
    };
    Block_Factor &E;
    int tile, L, D;
    cudaStream_t st;
    Gram_Options go;
    int64_t n = 0;
    int nt = 0;
    std::vector<int64_t> w;          // block widths
    int64_t *d_scale = nullptr;      // n
    int64_t *d_eref = nullptr;       // n entries, all 3 - 8 D
    int *d_flag = nullptr;
    std::vector<Dev> Lkk, Xkk, Zt;   // per block: L'_kk, X_kk, L'(below, k)^T
    std::map<std::pair<int64_t, int64_t>, std::unique_ptr<Mpf_Gemm>> updates;
    std::unique_ptr<Mpf_Gemm> former;
    int64_t former_n = 0;
    size_t store_bytes = 0;
    bool timing = false;
    // the correction product of each panel runs at the digits its size needs
    // (as the one-GPU recursion's correction_digits = -1), rounded up to a
    // multiple of digit_step, so that a solve's changing conditioning creates
    // few new products (each new digit count is a new product, with its plan,
    // tables and handle)
    static constexpr int digit_step = 16;
    int correction_digits(const Mpf_Batch &R, const Mpf_Batch &X)
    {
      const int d = main_engine().correction_digits(R, X);
      return std::min(D, (d + digit_step - 1) / digit_step * digit_step);
    }
    // the sweeps' diagonal solves X_kk v are refined once against L'_kk (as
    // Distributed_Q's)
    // vectors of the sweeps, kept per block: wk-long (6) and below-long (2)
    struct Sweep_Work
    {
      Dev vk, z, t, r, c, u, tb, xb;
    };
    std::vector<Sweep_Work> work;
    // C = op(At)^T B = At^T B with At^T lower triangular (At = X_kk^T or L'_kk^T)
    void panel_mm(const Mpf_Batch &At, const Mpf_Batch &B, Mpf_Batch &C, int digits)
    {
      main_engine().mm(At, true, B, false, C, digits, 1);
    }
    Dev state;
    // kept between factor() calls of the same size: the residue store and the
    // work slabs, so that an iteration doesn't map and unmap them again (the
    // solver doesn't retain its memory pool)
    int8_t *store = nullptr;
    size_t store_alloc = 0;
    // slabs of a block's work: W^T and C (b x n), LZ, R^T, the correction
    // (b x (n - b)), W_kk, X_kk^T and L'_kk^T (b x b); packed views of any
    // smaller shape fit in them
    Dev slabW, slabW2, slabC, slabCd, slabLZ, slabR, slabCr, slabZp, slabXt, slabLt,
      slabWkk;
    // Look-ahead (#1514): factor() runs on two streams of its own, each with
    // its own engine: sa (the panels, updates and residues; engine E1) and s2
    // (the diagonal tiles; engine E2), with events between them. The tiles are
    // a chain of small, latency-bound kernels on the critical path (13% of the
    // SMs active on average at n22, in bursts wider than that); sharing every
    // SM with sa's wide kernels made them 1.4x slower. So sa runs in a green
    // context of all but reserved_sms SMs, and s2 on the whole device at the
    // greatest priority: the reserved SMs are always free for the tiles, which
    // can still burst onto the rest (n22 on an H200: factor 1.072 s on one
    // stream; 0.921 s with two streams sharing all SMs; 0.871, 0.856 and
    // 0.860 s with 8, 16 and 24 reserved; 0.907 s with the tiles confined to
    // 32 SMs of their own). Without green contexts in the driver, sa is the
    // caller's stream. The bits are the same in every arrangement.
    static constexpr int reserved_sms = 16;
    std::unique_ptr<Block_Factor> E1, E2;
    cudaStream_t sa = nullptr, s2 = nullptr;
    cudaEvent_t ev_in = nullptr, ev_out = nullptr, ev_entry = nullptr,
                ev_exit = nullptr;
    CUgreenCtx green = nullptr;
    int sa_sms = 0; // SMs of sa's green context (0: none, sa is the caller's stream)
    Block_Factor &main_engine() { return E1 ? *E1 : E; }
    template <class F> static F driver_fn(const char *name)
    {
      void *f = nullptr;
      cudaDriverEntryPointQueryResult q;
      if(cudaGetDriverEntryPointByVersion(name, &f, CUDA_VERSION, cudaEnableDefault, &q)
           != cudaSuccess
         || q != cudaDriverEntryPointSuccess)
        return nullptr;
      return reinterpret_cast<F>(f);
    }
    // sa: a stream of a green context of all but reserved_sms SMs of this
    // device; false (and nothing created) if the driver can't
    bool make_green()
    {
      auto get = driver_fn<CUresult (*)(CUdevice *, int)>("cuDeviceGet");
      auto res = driver_fn<CUresult (*)(CUdevice, CUdevResource *, CUdevResourceType)>(
        "cuDeviceGetDevResource");
      auto split = driver_fn<CUresult (*)(CUdevResource *, unsigned *, const CUdevResource *,
                                          CUdevResource *, unsigned, unsigned)>(
        "cuDevSmResourceSplitByCount");
      auto desc = driver_fn<CUresult (*)(CUdevResourceDesc *, CUdevResource *, unsigned)>(
        "cuDevResourceGenerateDesc");
      auto create = driver_fn<CUresult (*)(CUgreenCtx *, CUdevResourceDesc, CUdevice, unsigned)>(
        "cuGreenCtxCreate");
      auto stream = driver_fn<CUresult (*)(CUstream *, CUgreenCtx, unsigned, int)>(
        "cuGreenCtxStreamCreate");
      if(!get || !res || !split || !desc || !create || !stream)
        return false;
      int ord = 0;
      BF_CHECK(cudaGetDevice(&ord));
      CUdevice dev;
      CUdevResource all, part[1], rest;
      unsigned groups = 1;
      if(get(&dev, ord) != CUDA_SUCCESS
         || res(dev, &all, CU_DEV_RESOURCE_TYPE_SM) != CUDA_SUCCESS
         || split(part, &groups, &all, &rest, 0, unsigned(reserved_sms)) != CUDA_SUCCESS
         || groups != 1 || rest.sm.smCount == 0)
        return false;
      CUdevResourceDesc d;
      if(desc(&d, &rest, 1) != CUDA_SUCCESS
         || create(&green, d, dev, CU_GREEN_CTX_DEFAULT_STREAM) != CUDA_SUCCESS)
        {
          green = nullptr;
          return false;
        }
      CUstream a = nullptr;
      if(stream(&a, green, CU_STREAM_NON_BLOCKING, 0) != CUDA_SUCCESS)
        {
          destroy_green();
          return false;
        }
      sa = a;
      sa_sms = int(rest.sm.smCount);
      return true;
    }
    void destroy_green()
    {
      auto destroy = driver_fn<CUresult (*)(CUgreenCtx)>("cuGreenCtxDestroy");
      if(green && destroy)
        destroy(green);
      green = nullptr;
    }
    void ensure_second()
    {
      if(E2)
        return;
      BF_CHECK(cudaEventCreateWithFlags(&ev_in, cudaEventDisableTiming));
      BF_CHECK(cudaEventCreateWithFlags(&ev_out, cudaEventDisableTiming));
      BF_CHECK(cudaEventCreateWithFlags(&ev_entry, cudaEventDisableTiming));
      BF_CHECK(cudaEventCreateWithFlags(&ev_exit, cudaEventDisableTiming));
      int lo = 0, hi = 0;
      BF_CHECK(cudaDeviceGetStreamPriorityRange(&lo, &hi));
      BF_CHECK(cudaStreamCreateWithPriority(&s2, cudaStreamNonBlocking, hi));
      // E's options, with a workspace of each engine's own (one per stream)
      Gram_Options o = E.options();
      o.workspace = nullptr;
      if(make_green())
        {
          E1 = std::make_unique<Block_Factor>(32, 1, L, D, o, sa);
          // the updates and the residue former share E1's workspace (on sa)
          go.workspace = E1->options().workspace;
        }
      else
        sa = st;
      E2 = std::make_unique<Block_Factor>(32, 1, L, D, o, s2);
      if(getenv("SDPB_GPU_VERBOSE"))
        printf("  [Q_Factor] look-ahead: panels and updates on %d SMs (0: all, "
               "no green contexts), diagonal tiles on all\n",
               sa_sms);
    }
    Dev in; // input(): the caller's Q, kept
    static Mpf_Batch view(const Dev &d, int64_t rows, int64_t cols)
    {
      Mpf_Batch v = d.b;
      v.rows = rows;
      v.cols = cols;
      v.ld = v.bstride = v.plane = 0;
      return v;
    }
    void release_store()
    {
      if(store)
        BF_CHECK(cudaFreeAsync(store, st));
      store = nullptr;
      store_alloc = 0;
    }
    void release_slabs()
    {
      for(Dev *d : {&slabW, &slabW2, &slabC, &slabCd, &slabLZ, &slabR, &slabCr, &slabZp,
                    &slabXt, &slabLt, &slabWkk})
        d->clear();
    }
    std::map<std::string, double> ms;
    std::chrono::steady_clock::time_point t0;
    Impl(Block_Factor &e, int t)
        : E(e), tile(t), L(e.limbs()), D(e.digits()), st(e.stream()),
          go(e.options())
    {
      if(tile <= 0 || tile % 32)
        throw std::invalid_argument("Q_Factor: tile % 32");
      go.basis_k = 0;
      go.fused_residues = true;
      go.cache_a = false;
      go.defer_crt_check = true;
      go.prime_group = 32;
      go.timing = false;
      BF_CHECK(cudaMalloc(&d_flag, sizeof(int)));
    }
    ~Impl()
    {
      release_store();
      release_slabs();
      work.clear();
      state.clear();
      Lkk.clear();
      Xkk.clear();
      Zt.clear();
      updates.clear();
      former.reset();
      cudaFree(d_scale);
      cudaFree(d_eref);
      cudaFree(d_flag);
      E1.reset();
      E2.reset();
      for(cudaEvent_t e : {ev_in, ev_out, ev_entry, ev_exit})
        if(e)
          cudaEventDestroy(e);
      if(s2)
        cudaStreamDestroy(s2);
      if(sa && sa != st)
        cudaStreamDestroy(sa);
      destroy_green();
    }
    // each phase is an NVTX range (of the host's issue, or with timing on of
    // the work: the phase timers synchronize), so that a profile can find
    // and attribute the factor's kernels
    void tic(const char *phase)
    {
      if(timing)
        {
          BF_CHECK(cudaStreamSynchronize(st));
          if(sa && sa != st)
            BF_CHECK(cudaStreamSynchronize(sa));
        }
      nvtxRangePushA(phase);
      t0 = std::chrono::steady_clock::now();
    }
    void toc(const char *phase)
    {
      if(timing)
        {
          BF_CHECK(cudaStreamSynchronize(st));
          if(sa && sa != st)
            BF_CHECK(cudaStreamSynchronize(sa));
        }
      nvtxRangePop();
      if(!timing)
        return;
      ms[phase] += std::chrono::duration<double, std::milli>(
                     std::chrono::steady_clock::now() - t0)
                     .count();
    }
    int64_t start(int k) const { return int64_t(k) * tile; }
    // the engines of this n: one basis for all, chosen for the longest sum
    // the update of block k's rows over `cols` columns (two per block: the
    // diagonal tile and the rest; one if they have the same width)
    Mpf_Gemm &update(int k, int64_t cols)
    {
      const int64_t m = w[k], kk = start(k);
      auto key = std::make_pair(int64_t(k), cols);
      auto it = updates.find(key);
      if(it == updates.end())
        {
          Gram_Options o = go;
          o.basis_k = n;
          it = updates
                 .emplace(key, std::make_unique<Mpf_Gemm>(int(m), int(cols), int(kk),
                                                          1, L, D, o, tile, sa))
                 .first;
        }
      return *it->second;
    }
    Mpf_Gemm &residue_former()
    {
      if(!former || former_n != n)
        {
          Gram_Options o = go;
          o.basis_k = n;
          former = std::make_unique<Mpf_Gemm>(32, 32, 32, 1, L, D, o, 32, sa);
          former_n = n;
        }
      return *former;
    }
    // out = op(a) v (a packed)
    void gemv(const Mpf_Batch &a, bool trans, const Mpf_Batch &v, Mpf_Batch &out)
    {
      Gemv_Spec s;
      s.no = trans ? a.cols : a.rows;
      s.nti = trans ? a.rows : a.cols;
      s.ao = trans ? a.lda() : 1;
      s.ati = trans ? 1 : a.lda();
      s.vti = 1;
      mpf_gemv(a, v, out, s, st);
    }
    // z = X v refined once against Lkk (trans: X^T, Lkk^T), as
    // Distributed_Q::triangular
    void ensure_work()
    {
      if(int(work.size()) == nt && state.b.m)
        return;
      work.clear();
      work.resize(nt);
      for(int k = 0; k < nt; ++k)
        {
          const int64_t wk = w[k], below = n - start(k) - wk;
          auto &q = work[k];
          for(Dev *d : {&q.vk, &q.z, &q.t, &q.r, &q.c, &q.u})
            *d = Dev(L, wk, 1);
          if(below > 0)
            {
              q.tb = Dev(L, below, 1);
              q.xb = Dev(L, below, 1);
            }
        }
      state = Dev(L, n, 1);
    }
    // z = X v refined once against Lkk (trans: X^T, Lkk^T), as
    // Distributed_Q::triangular (v is work[k].vk)
    void diagonal_solve(int k, bool trans)
    {
      auto &q = work[k];
      gemv(Xkk[k].b, trans, q.vk.b, q.z.b);
      gemv(Lkk[k].b, trans, q.z.b, q.t.b);
      mpf_batch_add(q.vk.b, q.t.b, -1, q.r.b, st);
      gemv(Xkk[k].b, trans, q.r.b, q.c.b);
      mpf_batch_add(q.z.b, q.c.b, 1, q.z.b, st);
    }
    // y = L'^-1 v (v, y: n x 1 packed; scaled space)
    void forward_scaled(const Mpf_Batch &v, Mpf_Batch &y)
    {
      ensure_work();
      BF_CHECK(cudaMemcpyAsync(state.b.m, v.m, size_t(L) * n * 4,
                               cudaMemcpyDeviceToDevice, st));
      BF_CHECK(cudaMemcpyAsync(state.b.e, v.e, size_t(n) * 8,
                               cudaMemcpyDeviceToDevice, st));
      for(int k = 0; k < nt; ++k)
        {
          const int64_t wk = w[k], r0 = start(k), below = n - r0 - wk;
          auto &q = work[k];
          tic("sweep: copies");
          mpf_sub_block(state.b, r0, 0, q.vk.b, false, st);
          toc("sweep: copies");
          if(timing)
            {
              // one product alone, then the solve (the same work as below)
              tic("sweep: one 512-wide product");
              gemv(Xkk[k].b, false, q.vk.b, q.z.b);
              toc("sweep: one 512-wide product");
            }
          tic("sweep: diagonal solves");
          diagonal_solve(k, false);
          toc("sweep: diagonal solves");
          tic("sweep: copies");
          mpf_sub_block(y, r0, 0, q.z.b, true, st);
          toc("sweep: copies");
          if(below > 0)
            {
              tic("sweep: off-diagonal product");
              gemv(Zt[k].b, true, q.z.b, q.tb.b);
              toc("sweep: off-diagonal product");
              tic("sweep: off-diagonal subtract");
              Mpf_Batch rest = state.b.block(r0 + wk, 0, below, 1);
              mpf_batch_add(rest, q.tb.b, -1, rest, st);
              toc("sweep: off-diagonal subtract");
            }
        }
    }
    // x = L'^-T y (scaled space)
    void backward_scaled(const Mpf_Batch &y, Mpf_Batch &x)
    {
      ensure_work();
      for(int k = nt - 1; k >= 0; --k)
        {
          const int64_t wk = w[k], r0 = start(k), below = n - r0 - wk;
          auto &q = work[k];
          mpf_sub_block(y, r0, 0, q.vk.b, false, st);
          if(below > 0)
            {
              mpf_sub_block(x, r0 + wk, 0, q.xb.b, false, st);
              gemv(Zt[k].b, false, q.xb.b, q.u.b);
              mpf_batch_add(q.vk.b, q.u.b, -1, q.vk.b, st);
            }
          diagonal_solve(k, true);
          mpf_sub_block(x, r0, 0, q.z.b, true, st);
        }
    }
    void scale_vector(Mpf_Batch &v, int sgn)
    {
      k_qf_scale_rows<<<nb(v.entries()), TH, 0, st>>>(v.e, d_scale, v.rows,
                                                      v.cols, 0, sgn);
      BF_CHECK(cudaGetLastError());
    }

    void factor(const Mpf_Batch &Q, Factor_Options diag)
    {
      if(Q.batch != 1 || Q.rows != Q.cols || Q.rows % 32 || Q.L != L)
        throw std::invalid_argument("Q_Factor::factor: shape");
      // all of factor() runs on sa and s2, after the caller's stream's work
      ensure_second();
      const cudaStream_t caller = this->st;
      BF_CHECK(cudaEventRecord(ev_entry, caller));
      BF_CHECK(cudaStreamWaitEvent(sa, ev_entry, 0));
      const cudaStream_t st = sa;
      if(n != Q.rows)
        {
          n = Q.rows;
          cudaFree(d_scale);
          cudaFree(d_eref);
          BF_CHECK(cudaMalloc(&d_scale, size_t(n) * 8));
          BF_CHECK(cudaMalloc(&d_eref, size_t(n) * 8));
          k_qf_fill<<<nb(n), TH, 0, st>>>(d_eref, n, 3 - 8LL * D);
          BF_CHECK(cudaGetLastError());
          updates.clear();
          release_store();
          release_slabs();
          work.clear();
          state.clear();
          Lkk.clear();
          Xkk.clear();
          Zt.clear();
        }
      nt = int((n + tile - 1) / tile);
      w.assign(nt, tile);
      w[nt - 1] = n - start(nt - 1);
      // the kept factor's buffers have the same shapes at every call of this n
      Lkk.resize(nt);
      Xkk.resize(nt);
      Zt.resize(nt);
      if(!slabW.b.m)
        {
          const int64_t b0 = w[0], below0 = n - w[0];
          slabW = Dev(L, b0, n);
          slabW2 = Dev(L, b0, n);
          slabC = Dev(L, b0, n);
          slabCd = Dev(L, b0, b0);
          slabWkk = Dev(L, b0, b0);
          slabXt = Dev(L, b0, b0);
          slabLt = Dev(L, b0, b0);
          if(below0 > 0)
            {
              slabLZ = Dev(L, b0, below0);
              slabR = Dev(L, b0, below0);
              slabCr = Dev(L, b0, below0);
              slabZp = Dev(L, b0, below0);
            }
        }
      BF_CHECK(cudaMemsetAsync(d_flag, 0, sizeof(int), st));
      tic("scales and store");
      k_qf_scales<<<nb(n), TH, 0, st>>>(Q.e, Q.lda(), n, L, d_scale);
      BF_CHECK(cudaGetLastError());
      // the store: row block I (I >= 1) holds the residues of its w[I] rows
      // over the I tile columns before it, ld = I tile, 3 planes per prime
      Mpf_Gemm &R = residue_former();
      const int r = int(R.gemm().basis().primes.size());
      std::vector<size_t> off(nt, 0);
      std::vector<int64_t> plane(nt, 0);
      size_t total = 0;
      for(int I = 1; I < nt; ++I)
        {
          plane[I] = w[I] * start(I);
          off[I] = total;
          total += (size_t(3) * r * plane[I] + 255) / 256 * 256;
        }
      store_bytes = total;
      if(store_alloc != total)
        {
          release_store();
          if(total)
            BF_CHECK(malloc_async_retry(reinterpret_cast<void **>(&store), total, st));
          store_alloc = total;
        }
      toc("scales and store");
      // Look-ahead (#1514): the diagonal tile k is factored on a second engine
      // and stream (E2, s2), driven from a host thread, while this stream does
      // the work that diag(k) doesn't need: the panel of block k-1 below block
      // k (with its kept residues) and the update of block k's rows right of
      // its diagonal tile. Only the panel's rows of block k+1, their residues
      // and the update of tile k+1 stay between two diagonal tiles. Every product is exact and rounded
      // once per entry, with per-column (or fixed) alignment, so a split by
      // columns changes no entry; the one choice made per piece is the panel
      // correction's digit count, from that piece's own residual (the error
      // bound of correction_digits holds entry by entry).
      int dev = 0;
      BF_CHECK(cudaGetDevice(&dev));
      struct V
      {
        Mpf_Batch b;
      };
      // the panel of block k over columns c0..c0+cols of its below part:
      // Z^T = X W^T, corrected once against L'_kk; then the bound and the
      // residues of the row blocks it covers. Wt: block k's W^T; X_kk^T and
      // L'_kk^T are in slabXt, slabLt
      auto panel_part = [&](int k, const Mpf_Batch &Wt, int64_t c0, int64_t cols) {
        const int64_t wk = w[k], r0 = start(k);
        tic("panel");
        V Xt{view(slabXt, wk, wk)}, Lt{view(slabLt, wk, wk)}, Zp{view(slabZp, wk, cols)},
          LZ{view(slabLZ, wk, cols)}, Rt{view(slabR, wk, cols)}, Cr{view(slabCr, wk, cols)};
        const Mpf_Batch Wb = Wt.block(0, wk + c0, wk, cols);
        panel_mm(Xt.b, Wb, Zp.b, 0);
        panel_mm(Lt.b, Zp.b, LZ.b, 0);
        mpf_batch_add(Wb, LZ.b, -1, Rt.b, st);
        panel_mm(Xt.b, Rt.b, Cr.b, correction_digits(Rt.b, Xkk[k].b));
        mpf_batch_add(Zp.b, Cr.b, 1, Zp.b, st);
        toc("panel");
        // the bound of the fixed alignment (|L'| < 2), then the kept residues
        tic("kept residues");
        k_qf_bound<<<nb(wk * cols), TH, 0, st>>>(Zp.b.m, Zp.b.e, wk * cols, L, 1, d_flag);
        BF_CHECK(cudaGetLastError());
        mpf_sub_block(Zt[k].b, 0, c0, Zp.b, true, st);
        for(int I = k + 1; I < nt; ++I)
          {
            const int64_t ci = start(I) - r0 - wk;
            if(ci < c0 || ci >= c0 + cols)
              continue;
            Mpf_Matrix A{Zt[k].b.m + ci * wk, Zt[k].b.e + ci * wk, L, wk, w[I],
                         wk, 0, Zt[k].b.entries()};
            R.stored_residues(A, d_eref, store + off[I], start(I), r0, plane[I]);
          }
        toc("kept residues");
      };
      // C = the update of block k's rows over columns c0..c0+cols (of the
      // M = n - start(k) from the diagonal on), from the kept residues
      auto update_part = [&](int k, int64_t c0, int64_t cols, Mpf_Batch &C) {
        update(k, cols).multiply_stored(
          [&](int i0) {
            return Rns_Gemm::Stored_Operand{
              store + off[k] + size_t(3) * i0 * plane[k], start(k), plane[k]};
          },
          [&](int i0, int j0, int pc) {
            const int64_t j = c0 + j0;
            const int I = k + int(j / tile);
            const int64_t row = j % tile;
            if(row + pc > w[I])
              throw std::logic_error("Q_Factor: a panel across row blocks");
            return Rns_Gemm::Stored_Operand{
              store + off[I] + size_t(3) * i0 * plane[I] + row * start(I),
              start(I), plane[I]};
          },
          d_eref, d_eref, C.m, C.e);
      };
      // the rest of the previous block's panel, if any
      int pend_k = -1;
      int64_t pend_c0 = 0, pend_cols = 0;
      Mpf_Batch pend_Wt;
      for(int k = 0; k < nt; ++k)
        {
          const int64_t wk = w[k], r0 = start(k), M = n - r0, below = M - wk;
          // W^T: rows r0.. of block column k = rows r0..r0+wk of Q (columns
          // r0..n), scaled, less the update from all finished columns; two
          // slabs, since the previous block's panel still reads its W^T
          tic("W copy");
          V Wt{view(k % 2 ? slabW2 : slabW, wk, M)};
          k_qf_scaled_copy<<<nb(wk * M), TH, 0, st>>>(
            Q.m + r0 * Q.lda() + r0, Q.e + r0 * Q.lda() + r0, Q.lda(), Q.pl(), wk,
            M, L, d_scale, r0, r0, Wt.b.m, Wt.b.e);
          BF_CHECK(cudaGetLastError());
          toc("W copy");
          if(k > 0)
            {
              tic("update product");
              V C{view(slabCd, wk, wk)};
              update_part(k, 0, wk, C.b);
              toc("update product");
              tic("update subtract");
              const Mpf_Batch Wd = Wt.b.block(0, 0, wk, wk);
              mpf_batch_add(Wd, C.b, -1, Wd, st);
              toc("update subtract");
            }
          // the diagonal tile, on the second stream
          tic("diagonal copy");
          V Wkk{view(slabWkk, wk, wk)};
          mpf_sub_block(Wt.b, 0, 0, Wkk.b, false, st);
          if(!Lkk[k].b.m)
            {
              Lkk[k] = Dev(L, wk, wk);
              Xkk[k] = Dev(L, wk, wk);
            }
          BF_CHECK(cudaEventRecord(ev_in, st));
          toc("diagonal copy");
          auto diag_done = std::async(std::launch::async, [&, k]() {
            BF_CHECK(cudaSetDevice(dev));
            BF_CHECK(cudaStreamWaitEvent(s2, ev_in, 0));
            const auto d0 = std::chrono::steady_clock::now();
            nvtxRangePushA("diagonal factor (second stream)");
            E2->factor(Wkk.b, Lkk[k].b, Xkk[k].b, diag);
            BF_CHECK(cudaEventRecord(ev_out, s2));
            double t = 0;
            if(timing)
              {
                BF_CHECK(cudaStreamSynchronize(s2));
                t = std::chrono::duration<double, std::milli>(
                      std::chrono::steady_clock::now() - d0)
                      .count();
              }
            nvtxRangePop();
            return t;
          });
          // meanwhile: the previous panel below block k, then the update of
          // block k's rows right of its tile (it reads those residues)
          if(pend_k >= 0)
            panel_part(pend_k, pend_Wt, pend_c0, pend_cols);
          pend_k = -1;
          if(k > 0 && below > 0)
            {
              tic("update product");
              V C{view(slabC, wk, below)};
              update_part(k, wk, below, C.b);
              toc("update product");
              tic("update subtract");
              const Mpf_Batch Wr = Wt.b.block(0, wk, wk, below);
              mpf_batch_add(Wr, C.b, -1, Wr, st);
              toc("update subtract");
            }
          tic("diagonal wait");
          const double tdiag = diag_done.get();
          BF_CHECK(cudaStreamWaitEvent(st, ev_out, 0));
          toc("diagonal wait");
          if(timing)
            ms["diagonal factor"] += tdiag;
          if(below == 0)
            break;
          // the panel's rows of block k+1 now, the rest during diag(k+1)
          tic("panel");
          V Xt{view(slabXt, wk, wk)}, Lt{view(slabLt, wk, wk)};
          mpf_transpose(Xkk[k].b, Xt.b, st);
          mpf_transpose(Lkk[k].b, Lt.b, st);
          if(!Zt[k].b.m)
            Zt[k] = Dev(L, wk, below);
          toc("panel");
          panel_part(k, Wt.b, 0, w[k + 1]);
          if(below > w[k + 1])
            {
              pend_k = k;
              pend_Wt = Wt.b;
              pend_c0 = w[k + 1];
              pend_cols = below - w[k + 1];
            }
        }
      tic("checks");
      E.check();
      if(E1)
        E1->check();
      E2->check();
      for(auto &u : updates)
        u.second->gemm().check();
      int flag = 0;
      BF_CHECK(cudaMemcpyAsync(&flag, d_flag, sizeof(int), cudaMemcpyDeviceToHost, st));
      BF_CHECK(cudaStreamSynchronize(st));
      BF_CHECK(cudaEventRecord(ev_exit, st));
      BF_CHECK(cudaStreamWaitEvent(caller, ev_exit, 0));
      toc("checks");
      if(flag)
        throw std::runtime_error(
          "Q_Factor: an entry of the factor left the bound |L'| < 2 of the fixed "
          "alignment: Q is not positive definite at the working precision");
    }
  };

  Q_Factor::Q_Factor(Block_Factor &E, int tile) : p_(new Impl(E, tile)) {}
  Q_Factor::~Q_Factor() = default;
  void Q_Factor::factor(const Mpf_Batch &Q, Factor_Options diag)
  {
    p_->factor(Q, diag);
  }
  int64_t Q_Factor::size() const { return p_->n; }
  size_t Q_Factor::store_bytes() const { return p_->store_bytes; }
  size_t Q_Factor::factor_bytes() const
  {
    size_t total = 0;
    for(const auto *v : {&p_->Lkk, &p_->Xkk, &p_->Zt})
      for(const auto &d : *v)
        total += size_t(d.b.entries()) * (4 * p_->L + 8);
    return total;
  }
  void Q_Factor::set_timing(bool on) { p_->timing = on; }
  const std::map<std::string, double> &Q_Factor::timings() const { return p_->ms; }
  void Q_Factor::reset_timings() { p_->ms.clear(); }

  void Q_Factor::solve(const Mpf_Batch &v, Mpf_Batch &out)
  {
    auto &s = *p_;
    if(v.rows != s.n || v.cols != 1 || out.rows != s.n || out.cols != 1
       || v.ld || out.ld)
      throw std::invalid_argument("Q_Factor::solve: shapes");
    // Q^-1 = D L'^-T L'^-1 D
    Impl::Dev sv(s.L, s.n, 1), y(s.L, s.n, 1);
    BF_CHECK(cudaMemcpyAsync(sv.b.m, v.m, size_t(s.L) * s.n * 4,
                             cudaMemcpyDeviceToDevice, s.st));
    BF_CHECK(cudaMemcpyAsync(sv.b.e, v.e, size_t(s.n) * 8,
                             cudaMemcpyDeviceToDevice, s.st));
    s.scale_vector(sv.b, -1);
    s.forward_scaled(sv.b, y.b);
    s.backward_scaled(y.b, out);
    s.scale_vector(out, -1);
  }

  void Q_Factor::forward(const Mpf_Batch &v, Mpf_Batch &out)
  {
    auto &s = *p_;
    if(v.rows != s.n || out.rows != s.n || out.cols != v.cols || v.ld || out.ld)
      throw std::invalid_argument("Q_Factor::forward: shapes");
    // L^-1 = L'^-1 D
    for(int64_t c = 0; c < v.cols; ++c)
      {
        Impl::Dev col(s.L, s.n, 1), y(s.L, s.n, 1);
        mpf_sub_block(v, 0, c, col.b, false, s.st);
        s.scale_vector(col.b, -1);
        s.forward_scaled(col.b, y.b);
        mpf_sub_block(out, 0, c, y.b, true, s.st);
      }
  }

  void Q_Factor::diagonal(Mpf_Batch &out)
  {
    auto &s = *p_;
    if(out.rows != s.n || out.cols != 1)
      throw std::invalid_argument("Q_Factor::diagonal: shape");
    for(int k = 0; k < s.nt; ++k)
      k_qf_diag<<<nb(s.w[k]), TH, 0, s.st>>>(s.Lkk[k].b.m, s.Lkk[k].b.e, s.w[k],
                                             s.L, s.d_scale, s.start(k), out.m,
                                             out.e, s.n);
    BF_CHECK(cudaGetLastError());
  }

  Mpf_Batch Q_Factor::input(int64_t n)
  {
    auto &s = *p_;
    if(!s.in.b.m || s.in.b.rows != n)
      s.in = Impl::Dev(s.L, n, n);
    return s.in.b;
  }

  void Q_Factor::export_factor(Mpf_Batch &Lf)
  {
    auto &s = *p_;
    if(Lf.rows != s.n || Lf.cols != s.n || Lf.ld)
      throw std::invalid_argument("Q_Factor::export_factor: shape");
    mpf_zero(Lf, s.st);
    for(int k = 0; k < s.nt; ++k)
      {
        const int64_t wk = s.w[k], r0 = s.start(k);
        k_qf_put<<<nb(wk * wk), TH, 0, s.st>>>(s.Lkk[k].b.m, s.Lkk[k].b.e, wk, wk,
                                               false, s.L, s.d_scale, r0, r0, Lf.m,
                                               Lf.e, s.n);
        if(s.Zt[k].b.m)
          k_qf_put<<<nb(s.Zt[k].b.entries()), TH, 0, s.st>>>(
            s.Zt[k].b.m, s.Zt[k].b.e, wk, s.Zt[k].b.cols, true, s.L, s.d_scale,
            r0 + wk, r0, Lf.m, Lf.e, s.n);
      }
    BF_CHECK(cudaGetLastError());
  }
}

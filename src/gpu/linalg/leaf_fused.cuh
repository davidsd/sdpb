// GPU backend for SDPB: fused base case of the batched block factorization:
// the Cholesky factor L of a BT x BT tile and its inverse X = L^-1 in one
// right-looking pass, one thread block per tile.
//
// Same number format and conventions as basecase.cuh (SDPviBe's base case,
// ported from SDPviBe by Antoine Tilloy, https://github.com/AntoineTilloy/SDPviBe,
// sdpvibe/basecase.py: WL limbs of wide fixed point with F = 32 LF fractional
// bits, products truncated below column LF - 2, the pivot reciprocal square
// root by precision-doubling Newton from a double); the pivot code below uses
// the ported Tile_Kernels as is.  Portions adapted from SDPviBe, Copyright (c)
// 2026 Antoine Tilloy, MIT License (docs/GPU_backend_credits.md).
//
// New here: SDPviBe's base case factors a tile in BT
// sequential column steps and then inverts the factor in BT more row steps,
// with the products in each step spread over 256 threads that copy their
// operands to local memory.  Here the inverse is accumulated column by
// column alongside the factorization (forward substitution L X = I, rows of X
// finished as the pivots appear), so a tile takes BT steps instead of 2 BT;
// each step's products are one per thread (up to 527 for BT = 32; with 512
// threads, steps 0-4 take a second round for the last <= 15), their
// operands read from shared memory (sign-magnitude, with top-limb bounds),
// their column sums in a three-word carry chain and their output limbs in
// registers.
//
// Step k (r = a_kk^-1/2, so that 1/l_kk = r):
//   A (one warp)    r by Newton; l_kk = a_kk r
//   B (BT groups)   Y_s = r x_{k,s} accumulated (s < k), Y_k = r = x_kk,
//                   Y_s = r a_sk = l_sk (s > k); written to X and L
//   C (all)         for i > k, 0 <= s <= i: T_is -= Y_i Y_s, with T = X
//                   (the accumulated row i of the inverse) for s <= k and T = A
//                   (the trailing Schur complement) for s > k
#pragma once

#include "basecase.cuh"

#include <cooperative_groups.h>

namespace sdpb_gpu
{
  namespace leaf_detail
  {
    typedef unsigned int u32;

    // (c2:c1:c0) += a b
    __device__ __forceinline__ void mac3(u32 &c0, u32 &c1, u32 &c2, u32 a,
                                         u32 b)
    {
      asm("mad.lo.cc.u32 %0, %3, %4, %0;\n\t"
          "madc.hi.cc.u32 %1, %3, %4, %1;\n\t"
          "addc.u32 %2, %2, 0;"
          : "+r"(c0), "+r"(c1), "+r"(c2)
          : "r"(a), "r"(b));
    }

    // res = (x y) >> F for magnitudes x, y (top nonzero limbs ta, tb; -1 if
    // zero), columns below LF - 2 dropped as in Tile_Kernels::mulfx (t = 0)
    template <int WL, int LF>
    __device__ __forceinline__ void mag_mul(u32 (&res)[WL], const u32 *x,
                                            int ta, const u32 *y, int tb)
    {
      u32 c0 = 0, c1 = 0, c2 = 0;
#pragma unroll
      for(int k = LF - 2; k < LF + WL; ++k)
        {
          const int i0 = max(0, k - tb), i1 = min(ta, k);
          // two independent chains for latency, merged at the column's end
          u32 d0 = 0, d1 = 0, d2 = 0;
          int i = i0;
          for(; i + 1 <= i1; i += 2)
            {
              const u32 xa = x[i], ya = y[k - i], xb = x[i + 1],
                        yb = y[k - i - 1];
              mac3(c0, c1, c2, xa, ya);
              mac3(d0, d1, d2, xb, yb);
            }
          if(i <= i1)
            mac3(c0, c1, c2, x[i], y[k - i]);
          asm("add.cc.u32 %0, %0, %3;\n\t"
              "addc.cc.u32 %1, %1, %4;\n\t"
              "addc.u32 %2, %2, %5;"
              : "+r"(c0), "+r"(c1), "+r"(c2)
              : "r"(d0), "r"(d1), "r"(d2));
          if(k >= LF)
            res[k - LF] = c0;
          c0 = c1;
          c1 = c2;
          c2 = 0;
        }
    }

    // the same for ta < NX, tb < NY (x an entry of L, |x| < 2^32): x in
    // registers, a fixed set of products (zero limbs contribute nothing), no
    // data-dependent branches
    template <int WL, int LF, int NX, int NY = NX>
    __device__ __forceinline__ void mag_mul_small(u32 (&res)[WL], const u32 *x,
                                                  const u32 *y)
    {
      static_assert(NX - 1 + NY - 1 < LF + WL, "NX + NY");
      u32 xr[NX];
#pragma unroll
      for(int i = 0; i < NX; ++i)
        xr[i] = x[i];
      u32 c0 = 0, c1 = 0, c2 = 0;
#pragma unroll
      for(int k = LF - 2; k < LF + WL; ++k)
        {
#pragma unroll
          for(int i = (k - (NY - 1) > 0 ? k - (NY - 1) : 0);
              i <= (k < NX - 1 ? k : NX - 1); ++i)
            mac3(c0, c1, c2, xr[i], y[k - i]);
          if(k >= LF)
            res[k - LF] = c0;
          c0 = c1;
          c1 = c2;
          c2 = 0;
        }
    }

    template <int WL>
    __device__ __forceinline__ int top_reg(const u32 (&a)[WL])
    {
      int t = -1;
#pragma unroll
      for(int w = 0; w < WL; ++w)
        t = a[w] ? w : t;
      return t;
    }

    // t (global, two's complement) -= v (add: += v), v a magnitude; four
    // limbs at a time
    template <int WL>
    __device__ __forceinline__ void rmw(u32 *t, const u32 (&v)[WL], bool add)
    {
      static_assert(WL % 4 == 0, "WL % 4");
      uint4 *t4 = reinterpret_cast<uint4 *>(t);
      long long c = 0;
      auto step = [&](u32 &a, u32 b) {
        const long long s = add ? (long long)a + b + c : (long long)a - b + c;
        a = u32(s);
        c = s >> 32;
      };
#pragma unroll
      for(int q = 0; q < WL / 4; ++q)
        {
          uint4 z = t4[q];
          step(z.x, v[4 * q]);
          step(z.y, v[4 * q + 1]);
          step(z.z, v[4 * q + 2]);
          step(z.w, v[4 * q + 3]);
          t4[q] = z;
        }
    }

    // global two's complement -> shared magnitude, sign, top limb
    template <int WL>
    __device__ __forceinline__ void load_mag(const u32 *g, u32 *m, int &top,
                                             int &neg)
    {
      u32 a[WL];
      const uint4 *g4 = reinterpret_cast<const uint4 *>(g);
#pragma unroll
      for(int q = 0; q < WL / 4; ++q)
        {
          const uint4 z = g4[q];
          a[4 * q] = z.x;
          a[4 * q + 1] = z.y;
          a[4 * q + 2] = z.z;
          a[4 * q + 3] = z.w;
        }
      neg = int(a[WL - 1] >> 31);
      unsigned long long c = 1;
#pragma unroll
      for(int w = 0; w < WL; ++w)
        if(neg)
          {
            const unsigned long long s = (unsigned long long)(~a[w]) + c;
            a[w] = u32(s);
            c = s >> 32;
          }
#pragma unroll
      for(int w = 0; w < WL; ++w)
        m[w] = a[w];
      top = top_reg<WL>(a);
    }

    // magnitude (registers) with sign -> global two's complement
    template <int WL>
    __device__ __forceinline__ void store_signed(u32 *g, const u32 (&v)[WL],
                                                 bool neg)
    {
      uint4 *g4 = reinterpret_cast<uint4 *>(g);
      unsigned long long c = 1;
      auto f = [&](u32 b) -> u32 {
        if(!neg)
          return b;
        const unsigned long long s = (unsigned long long)(~b) + c;
        c = s >> 32;
        return u32(s);
      };
#pragma unroll
      for(int q = 0; q < WL / 4; ++q)
        {
          const u32 a0 = f(v[4 * q]), a1 = f(v[4 * q + 1]),
                    a2 = f(v[4 * q + 2]), a3 = f(v[4 * q + 3]);
          g4[q] = make_uint4(a0, a1, a2, a3);
        }
    }

    // a_kk -> r = a_kk^-1/2 (R: magnitude, rtop: its top limb) and, in
    // place, l_kk = a_kk r: Newton as in Tile_Kernels::wrsqrt, one thread
    template <int WL, int LF, int BT>
    __device__ __noinline__ void pivot_rsqrt(u32 *akk, u32 *R, int *rtop)
    {
      using K = Tile_Kernels<WL, LF, BT>;
      u32 d[WL], r[WL], t1[WL], t2[WL];
      K::cpy(d, akk);
      K::from_double(r, 1.0 / sqrt(K::to_double(d)));
      for(int bits = 100;; bits *= 2)
        {
          int t = bits / 32 + 2;
          if(t >= WL)
            t = 0;
          K::mulfx(t1, d, r, t);  // d r
          K::mulfx(t2, t1, r, t); // d r^2
          K::zero(t1);
          t1[LF] = 1;
          K::subfrom(t1, t2);     // 1 - d r^2
          K::mulfx(t2, r, t1, t);
          K::shr1(t2);
          K::addto(r, t2);        // r += r (1 - d r^2) / 2
          if(t == 0)
            break;
        }
      K::mulfx(t1, d, r, 0);      // l_kk = a_kk r
      K::cpy(akk, t1);
      K::cpy(R, r);
      *rtop = K::topl(r);
    }

    // ---- products and sums spread over a group of G lanes (G | 32, the group
    // G-aligned in its warp; every lane of the group calls with the same
    // arguments).  Operands and results are magnitudes in shared memory.
    template <int G> __device__ __forceinline__ unsigned group_mask()
    {
      return G == 32 ? 0xffffffffu
                     : (((1u << G) - 1) << ((threadIdx.x & 31) & ~(G - 1)));
    }
    template <int G> __device__ __forceinline__ int group_lane()
    {
      return threadIdx.x & (G - 1);
    }
    // value at position j - d (d = 1, 2) of a strided vector: position
    // j = g + G m lives in lane g, slot m
    template <int G, int M>
    __device__ __forceinline__ void shift_up(const u32 (&v)[M], u32 (&o)[M],
                                             int d, unsigned mask)
    {
      const int g = group_lane<G>(), src = (g - d) & (G - 1);
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const u32 a = __shfl_sync(mask, v[m], src, G);
          const u32 b = m ? __shfl_sync(mask, v[m ? m - 1 : 0], src, G) : 0u;
          o[m] = g >= d ? a : b;
        }
    }
    // bit j (position j = g + G m: lane g of the group, slot m) of a 0/1
    // vector, as a 64-bit mask
    template <int G, int M>
    __device__ __forceinline__ unsigned long long
    group_bits(const bool (&v)[M], unsigned mask)
    {
      const int base = (threadIdx.x & 31) & ~(G - 1);
      unsigned long long r = 0;
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          unsigned b = __ballot_sync(mask, v[m]) >> base;
          if(G < 32)
            b &= (1u << (G < 32 ? G : 0)) - 1u;
          r |= (unsigned long long)b << (G * m);
        }
      return r;
    }
    // a carry (add) or borrow (!add) chain over the limbs at once: gen[j]
    // (0/1) goes into position j + 1, and passes on through limbs that are
    // all ones (add) or zero (!add); out of the top it is dropped.  The same
    // result as moving it up limb by limb (carry lookahead on the masks: the
    // carry into bit j of the sum gen + (gen | prop), which obeys
    // c_{j+1} = gen_j | (prop_j & c_j)).  A position with gen is never
    // prop (it has just wrapped), so each takes at most one carry, as there.
    template <int G, int M>
    __device__ __forceinline__ void chain(u32 (&limb)[M], const bool (&gen)[M],
                                          bool add, unsigned mask)
    {
      if constexpr(G * M > 64)
        {
          // too many positions for one mask: limb by limb
          bool c[M];
#pragma unroll
          for(int m = 0; m < M; ++m)
            c[m] = gen[m];
          for(;;)
            {
              bool any = false;
#pragma unroll
              for(int m = 0; m < M; ++m)
                any = any || c[m];
              if(!__any_sync(mask, any))
                return;
              u32 cv[M], ci[M];
#pragma unroll
              for(int m = 0; m < M; ++m)
                cv[m] = c[m];
              shift_up<G, M>(cv, ci, 1, mask);
#pragma unroll
              for(int m = 0; m < M; ++m)
                {
                  const u32 before = limb[m];
                  limb[m] += add ? ci[m] : 0u - ci[m];
                  c[m] = ci[m] && before == (add ? 0xffffffffu : 0u);
                }
            }
        }
      else
        {
      bool pr[M];
#pragma unroll
      for(int m = 0; m < M; ++m)
        pr[m] = limb[m] == (add ? 0xffffffffu : 0u);
      const unsigned long long gm = group_bits<G, M>(gen, mask),
                               pm = group_bits<G, M>(pr, mask),
                               a = gm | pm, cin = (gm + a) ^ gm ^ a;
      const int g = threadIdx.x & (G - 1);
#pragma unroll
      for(int m = 0; m < M; ++m)
        if((cin >> (g + G * m)) & 1)
          limb[m] += add ? 1u : 0xffffffffu;
        }
    }

    // limbs (u32) plus small carries c <= 2 (value at position j + 1):
    // propagate.  One step by hand leaves carries of 0/1, then the chain.
    template <int G, int M>
    __device__ __forceinline__ void carry_out(u32 (&limb)[M], u32 (&c)[M],
                                              unsigned mask)
    {
      u32 ci[M];
      shift_up<G, M>(c, ci, 1, mask);
      bool gen[M];
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const unsigned long long s = (unsigned long long)limb[m] + ci[m];
          limb[m] = u32(s);
          gen[m] = (s >> 32) != 0;
        }
      chain<G, M>(limb, gen, true, mask);
    }
    // top nonzero limb of a strided vector (output limb p = j + off; limbs
    // at p < 0 are not part of the output), -1 if 0
    template <int G, int M>
    __device__ __forceinline__ int group_top(const u32 (&limb)[M], int off,
                                             unsigned mask)
    {
      unsigned t = 0;
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const int p = group_lane<G>() + G * m + off;
          if(limb[m] && p >= 0)
            t = max(t, unsigned(p + 1));
        }
      return int(__reduce_max_sync(mask, t)) - 1;
    }

    // out = (x y) >> F, as mulfx(out, x, y, t): only the top t limbs of x and
    // y (all if t = 0), columns below max(LF - 2, la + lb) dropped.  Column k
    // in lane (k - kmin) mod G as a three-word sum, then the words moved up to
    // their limbs and the carries propagated across the group.  Returns the
    // top limb of out.
    // column bounds of (x y) >> F as mulfx(out, x, y, t): only the top t limbs
    // of x and y (all if t = 0), columns below max(LF - 2, la + lb) dropped
    template <int WL, int LF> struct Gcols
    {
      int la, lb, kmin, kmax;
      __device__ Gcols(int ta, int tb, int t)
          : la(t ? max(0, ta - t + 1) : 0), lb(t ? max(0, tb - t + 1) : 0),
            kmin(max(LF - 2, la + lb)), kmax(min(ta + tb, LF + WL - 1))
      {}
    };

    // the three-word sums of columns kmin + g + G m (lane g of a group of G),
    // over part `part` of PARTS of each column's terms (contiguous ranges of
    // i): the parts' sums add up to the whole column's, exactly
    template <int WL, int LF, int G, int PARTS = 1>
    __device__ __forceinline__ void
    gcols(const u32 *x, int ta, const u32 *y, int tb, const Gcols<WL, LF> &b,
          int part, u32 (&w0)[(WL + 4 + G - 1) / G],
          u32 (&w1)[(WL + 4 + G - 1) / G], u32 (&w2)[(WL + 4 + G - 1) / G])
    {
      constexpr int M = (WL + 4 + G - 1) / G;
      const int g = group_lane<G>();
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const int k = b.kmin + g + G * m;
          u32 c0 = 0, c1 = 0, c2 = 0;
          if(k <= b.kmax && ta >= 0 && tb >= 0)
            {
              int i0 = max(b.la, k - tb), i1 = min(ta, k - b.lb);
              if(PARTS > 1)
                {
                  const int per = (i1 - i0 + PARTS) / PARTS;
                  i0 += part * per;
                  i1 = min(i1, i0 + per - 1);
                }
              u32 d0 = 0, d1 = 0, d2 = 0;
              int i = i0;
              auto two = [&]() {
                const u32 xa = x[i], ya = y[k - i], xb = x[i + 1],
                          yb = y[k - i - 1];
                mac3(c0, c1, c2, xa, ya);
                mac3(d0, d1, d2, xb, yb);
              };
              if constexpr(PARTS == 1)
                for(; i + 1 <= i1; i += 2)
                  two();
              else
                // not unrolled: with PARTS > 1 the unrolled loop (nvcc
                // 12.9) made out-of-bounds shared loads (compute-sanitizer)
                // although i stayed in [i0, i1] (printed); cause not found
                // (#1515)
#pragma unroll 1
                for(; i + 1 <= i1; i += 2)
                  two();
              if(i <= i1)
                mac3(c0, c1, c2, x[i], y[k - i]);
              asm("add.cc.u32 %0, %0, %3;\n\t"
                  "addc.cc.u32 %1, %1, %4;\n\t"
                  "addc.u32 %2, %2, %5;"
                  : "+r"(c0), "+r"(c1), "+r"(c2)
                  : "r"(d0), "r"(d1), "r"(d2));
            }
          w0[m] = c0;
          w1[m] = c1;
          w2[m] = c2;
        }
    }

    // the columns' three-word sums moved up to their limbs, the carries
    // propagated across the group, the limbs >= LF stored in out (zeroed
    // before); returns the top limb of out
    template <int WL, int LF, int G>
    __device__ int gfinish(u32 *out, int kmin, u32 (&w0)[(WL + 4 + G - 1) / G],
                           u32 (&w1)[(WL + 4 + G - 1) / G],
                           u32 (&w2)[(WL + 4 + G - 1) / G])
    {
      constexpr int M = (WL + 4 + G - 1) / G;
      const unsigned mask = group_mask<G>();
      const int g = group_lane<G>();
      u32 p1[M], p2[M], limb[M], c[M];
      shift_up<G, M>(w1, p1, 1, mask);
      shift_up<G, M>(w2, p2, 2, mask);
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const unsigned long long u
            = (unsigned long long)w0[m] + p1[m] + p2[m];
          limb[m] = u32(u);
          c[m] = u32(u >> 32);
        }
      carry_out<G, M>(limb, c, mask);
      __syncwarp(mask);
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const int p = kmin + g + G * m - LF;
          if(p >= 0 && p < WL)
            out[p] = limb[m];
        }
      const int top = group_top<G, M>(limb, kmin - LF, mask);
      __syncwarp(mask);
      return min(top, WL - 1);
    }

    // out = (x y) >> F, as mulfx(out, x, y, t): only the top t limbs of x and
    // y (all if t = 0), columns below max(LF - 2, la + lb) dropped.  Column k
    // in lane (k - kmin) mod G as a three-word sum, then the words moved up to
    // their limbs and the carries propagated across the group.  Returns the
    // top limb of out.
    template <int WL, int LF, int G>
    __device__ int gmag_mul(u32 *out, const u32 *x, int ta, const u32 *y,
                            int tb, int t)
    {
      constexpr int M = (WL + 4 + G - 1) / G;
      const unsigned mask = group_mask<G>();
      const int g = group_lane<G>();
      for(int w = g; w < WL; w += G)
        out[w] = 0;
      if(ta < 0 || tb < 0)
        {
          __syncwarp(mask);
          return -1;
        }
      const Gcols<WL, LF> b(ta, tb, t);
      u32 w0[M], w1[M], w2[M];
      gcols<WL, LF, G>(x, ta, y, tb, b, 0, w0, w1, w2);
      return gfinish<WL, LF, G>(out, b.kmin, w0, w1, w2);
    }

    // ---- the pivot's products over PW warps (bit for bit gmag_mul<.., 32>):
    // warp 0 runs the pivot and posts each product; warps 1 .. PW - 1
    // (piv_helper) sum their part of every column's terms, and warp 0 adds
    // the parts and finishes.  Named barrier 1 over the PW warps.
    template <int WL, int PW> struct Piv_Share
    {
      static constexpr int M = (WL + 4 + 31) / 32;
      const u32 *x, *y;
      int ta, tb, t, done;
      u32 part[PW > 1 ? PW - 1 : 1][M][3][32];
    };
    // bar.sync is barrier.sync.aligned: every lane of a warp must reach it
    // together, and a warp that arrives diverged (as after gcols' rolled loop
    // over PARTS, whose trip count depends on the lane) can be counted twice,
    // releasing the barrier before the other warp's part is posted (#1545:
    // compute-sanitizer synccheck, and S331's nondeterministic Q at n22).  So
    // the warp reconverges first, and the barrier is the non-aligned form,
    // which counts threads.
    template <int PW> __device__ __forceinline__ void piv_bar()
    {
      __syncwarp();
      asm volatile("barrier.sync 1, %0;" ::"r"(32 * PW) : "memory");
    }
    template <int WL, int LF, int PW>
    __device__ int pmul(Piv_Share<WL, PW> *ps, u32 *out, const u32 *x, int ta,
                        const u32 *y, int tb, int t)
    {
      if constexpr(PW == 1)
        return gmag_mul<WL, LF, 32>(out, x, ta, y, tb, t);
      else
        {
          constexpr int M = (WL + 4 + 31) / 32;
          const int g = threadIdx.x & 31;
          if(g == 0)
            {
              ps->x = x;
              ps->y = y;
              ps->ta = ta;
              ps->tb = tb;
              ps->t = t;
              ps->done = 0;
            }
          for(int w = g; w < WL; w += 32)
            out[w] = 0;
          __syncwarp();
          piv_bar<PW>();
          const Gcols<WL, LF> b(ta, tb, t);
          u32 w0[M], w1[M], w2[M];
          gcols<WL, LF, 32, PW>(x, ta, y, tb, b, 0, w0, w1, w2);
          piv_bar<PW>();
          for(int h = 0; h < PW - 1; ++h)
#pragma unroll
            for(int m = 0; m < M; ++m)
              asm("add.cc.u32 %0, %0, %3;\n\t"
                  "addc.cc.u32 %1, %1, %4;\n\t"
                  "addc.u32 %2, %2, %5;"
                  : "+r"(w0[m]), "+r"(w1[m]), "+r"(w2[m])
                  : "r"(ps->part[h][m][0][g]), "r"(ps->part[h][m][1][g]),
                    "r"(ps->part[h][m][2][g]));
          if(ta < 0 || tb < 0)
            {
              __syncwarp();
              return -1;
            }
          return gfinish<WL, LF, 32>(out, b.kmin, w0, w1, w2);
        }
    }
    // warp 0: the pivot is done; releases the helpers
    template <int WL, int PW> __device__ void piv_done(Piv_Share<WL, PW> *ps)
    {
      if constexpr(PW > 1)
        {
          if((threadIdx.x & 31) == 0)
            ps->done = 1;
          __syncwarp();
          piv_bar<PW>();
        }
    }
    // warps 1 .. PW - 1, until piv_done
    template <int WL, int LF, int PW>
    __device__ void piv_helper(Piv_Share<WL, PW> *ps)
    {
      constexpr int M = (WL + 4 + 31) / 32;
      const int w = threadIdx.x >> 5, g = threadIdx.x & 31;
      for(;;)
        {
          piv_bar<PW>();
          if(ps->done)
            break;
          const u32 *x = ps->x, *y = ps->y;
          const int ta = ps->ta, tb = ps->tb, t = ps->t;
          const Gcols<WL, LF> b(ta, tb, t);
          u32 w0[M], w1[M], w2[M];
          gcols<WL, LF, 32, PW>(x, ta, y, tb, b, w, w0, w1, w2);
#pragma unroll
          for(int m = 0; m < M; ++m)
            {
              ps->part[w - 1][m][0][g] = w0[m];
              ps->part[w - 1][m][1][g] = w1[m];
              ps->part[w - 1][m][2][g] = w2[m];
            }
          piv_bar<PW>();
        }
    }

    // one warp: R = a_kk^-1/2 by r <- r (3 - a_kk r^2) / 2 (the Newton step
    // of Tile_Kernels::wrsqrt, same precision schedule), l_kk = a_kk r written
    // to akk.  Dm, T1, T2: shared scratch of WL limbs.
    // loaded: a_kk is already in Dm (look-ahead), not read from akk
    // PW > 1: the products over PW warps (pmul; ps their shared state), the
    // same bits
    template <int WL, int LF, int BT, int PW = 1>
    __device__ void pivot_warp(u32 *akk, u32 *R, int *rtop, u32 *Dm, u32 *T1,
                               u32 *T2, bool loaded = false,
                               u32 *lout = nullptr,
                               Piv_Share<WL, PW> *ps = nullptr)
    {
      using K = Tile_Kernels<WL, LF, BT>;
      constexpr int M = (WL + 31) / 32;
      const unsigned mask = 0xffffffffu;
      const int g = threadIdx.x & 31;
      u32 v[M];
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const int p = g + 32 * m;
          v[m] = p < WL ? (loaded ? Dm[p] : akk[p]) : 0u;
          if(p < WL)
            {
              Dm[p] = v[m];
              R[p] = 0;
            }
        }
      const int dtop = group_top<32, M>(v, 0, mask);
      __syncwarp();
      // the start r0 = 1/sqrt(d) as K::from_double(K::to_double(d)), its
      // (<= 4) limbs written to R straight from the registers, and its top
      // limb (0 if r0 = 0)
      int rt = 0;
      if(g == 0)
        {
          if(Dm[WL - 1] >> 31) // d < 0 (not positive definite): as before
            {
              u32 r0[WL];
              K::from_double(r0, 1.0 / sqrt(K::to_double(Dm)));
              for(int p = 0; p < WL; ++p)
                if(r0[p])
                  {
                    R[p] = r0[p];
                    rt = p;
                  }
            }
          else
            {
              const int t = max(dtop, 0); // K::topl
              double dv = (double)Dm[t];
              if(t >= 1)
                dv = dv * 4294967296.0 + (double)Dm[t - 1];
              if(t >= 2)
                dv = dv * 4294967296.0 + (double)Dm[t - 2];
              dv = ldexp(dv, 32 * (max(t - 2, 0)) - 32 * LF);
              int e;
              const double fm = frexp(1.0 / sqrt(dv), &e);
              unsigned long long mi = (unsigned long long)ldexp(fm, 53);
              int pos = e - 53 + 32 * LF;
              if(pos < 0)
                {
                  mi >>= (-pos);
                  pos = 0;
                }
              const int li = pos / 32, sh = pos % 32;
              unsigned __int128 w = ((unsigned __int128)mi) << sh;
              for(int q = 0; q < 4 && li + q < WL; q++)
                {
                  const u32 lw = (u32)(w & 0xFFFFFFFFu);
                  R[li + q] = lw;
                  if(lw)
                    rt = li + q;
                  w >>= 32;
                }
            }
        }
      __syncwarp();
      int top = __shfl_sync(mask, rt, 0);
      for(int bits = 100;; bits *= 2)
        {
          int t = bits / 32 + 2;
          if(t >= WL)
            t = 0;
          int t1 = pmul<WL, LF, PW>(ps, T1, Dm, dtop, R, top, t); // d r
          int t2 = pmul<WL, LF, PW>(ps, T2, T1, t1, R, top, t);   // d r^2
          // T1 = 3 - T2 (positive)
          u32 l[M], b[M];
#pragma unroll
          for(int m = 0; m < M; ++m)
            {
              const int p = g + 32 * m;
              const long long s
                = (long long)(p == LF ? 3u : 0u) - (p < WL ? T2[p] : 0u);
              l[m] = u32(s);
              b[m] = s < 0;
            }
          {
            bool gen[M];
#pragma unroll
            for(int m = 0; m < M; ++m)
              gen[m] = b[m] != 0;
            chain<32, M>(l, gen, false, mask);
          }
#pragma unroll
          for(int m = 0; m < M; ++m)
            if(g + 32 * m < WL)
              T1[g + 32 * m] = l[m];
          t1 = group_top<32, M>(l, 0, mask);
          __syncwarp();
          pmul<WL, LF, PW>(ps, T2, R, top, T1, t1, t); // r (3 - d r^2)
          // R = T2 / 2
#pragma unroll
          for(int m = 0; m < M; ++m)
            {
              const int p = g + 32 * m;
              l[m] = p < WL ? T2[p] : 0u;
            }
#pragma unroll
          for(int m = 0; m < M; ++m)
            {
              const int p = g + 32 * m;
              const u32 hi_same = __shfl_down_sync(mask, l[m], 1);
              const u32 hi_next = __shfl_sync(mask, l[m + 1 < M ? m + 1 : m], 0);
              u32 hi = g < 31 ? hi_same : (m + 1 < M ? hi_next : 0u);
              if(p + 1 >= WL)
                hi = 0;
              if(p < WL)
                R[p] = (l[m] >> 1) | (hi << 31);
            }
          __syncwarp();
#pragma unroll
          for(int m = 0; m < M; ++m)
            {
              const int p = g + 32 * m;
              l[m] = p < WL ? R[p] : 0u;
            }
          top = group_top<32, M>(l, 0, mask);
          if(t == 0)
            break;
        }
      pmul<WL, LF, PW>(ps, T1, Dm, dtop, R, top, 0); // l_kk = d r
      for(int p = g; p < WL; p += 32)
        (lout ? lout : akk)[p] = T1[p];
      if(g == 0)
        *rtop = top;
      __syncwarp();
    }

    // look-ahead (one warp): d = a_jj - Y_j^2 (the last update of the next
    // pivot, j = k + 1) into Dm, then pivot_warp on it
    template <int WL, int LF, int BT, int PW = 1>
    __device__ void next_pivot(u32 *ajj, const u32 *Yj, int ytop_j, u32 *R,
                               int *rtop, u32 *Dm, u32 *T1, u32 *T2,
                               u32 *lout = nullptr,
                               Piv_Share<WL, PW> *ps = nullptr)
    {
      constexpr int M = (WL + 31) / 32;
      const unsigned mask = 0xffffffffu;
      const int g = threadIdx.x & 31;
      pmul<WL, LF, PW>(ps, T1, Yj, ytop_j, Yj, ytop_j, 0);
      u32 l[M], b[M];
#pragma unroll
      for(int m = 0; m < M; ++m)
        {
          const int p = g + 32 * m;
          const long long sv
            = p < WL ? (long long)ajj[p] - (long long)T1[p] : 0LL;
          l[m] = u32(sv);
          b[m] = sv < 0;
        }
      {
        bool gen[M];
#pragma unroll
        for(int m = 0; m < M; ++m)
          gen[m] = b[m] != 0;
        chain<32, M>(l, gen, false, mask);
      }
#pragma unroll
      for(int m = 0; m < M; ++m)
        if(g + 32 * m < WL)
          Dm[g + 32 * m] = l[m];
      __syncwarp();
      pivot_warp<WL, LF, BT, PW>(ajj, R, rtop, Dm, T1, T2, true, lout, ps);
    }

    // a group of G lanes: global two's complement -> shared magnitude; returns
    // the top limb, sets neg
    template <int WL, int G>
    __device__ int group_load_mag(const u32 *src, u32 *dst, bool &neg)
    {
      const unsigned mask = group_mask<G>();
      const int g = group_lane<G>();
      neg = int(src[WL - 1]) < 0;
      unsigned low = WL;
      for(int w = g; w < WL; w += G)
        if(src[w])
          low = min(low, unsigned(w));
      low = __reduce_min_sync(mask, low);
      unsigned top = 0;
      for(int w = g; w < WL; w += G)
        {
          const u32 v = src[w];
          const u32 mg = !neg ? v : unsigned(w) < low ? 0u : unsigned(w) == low ? 0u - v : ~v;
          dst[w] = mg;
          if(mg)
            top = max(top, unsigned(w + 1));
        }
      __syncwarp(mask);
      return int(__reduce_max_sync(mask, top)) - 1;
    }
  }

  // A: tiles (entry-major, as in basecase.cuh), SPD and equilibrated; on exit
  // its lower triangle holds L.  X: on exit the lower triangle of L^-1, upper
  // triangle zero.  prof (optional): per tile, 5 numbers summed over the steps:
  // clock cycles of thread 0 in phases A, B, C; with LA, also warp 0's next
  // pivot in C, and the span of C's updates (to the last thread's end).
  // WARP: the pivot by one warp and row/column k by groups of NT / BT lanes
  // (gmag_mul) instead of one thread each
  // LA (with WARP): look-ahead: warp 0 updates and factors the next pivot
  // during phase C, which the other warps do; phase B loads its own operands
  // CB (with LA): a tile per cluster of CB blocks (launch_leaf_cluster).
  // Every block computes the pivots and row/column k itself (the same
  // arithmetic, so the same values; only block 0 stores them); phase C's
  // updates are split between the blocks, and a cluster barrier ends each
  // step.  The arithmetic, and so every bit of L and X, is that of CB = 1.
  // l_kk goes through shared memory and is stored by block 0 only after the
  // barrier, since the other blocks read a_kk until then.
  // PW (with LA): the pivots' products over warps 0 .. PW - 1 (pmul), phase
  // C's updates over the rest; the same bits
  template <int WL, int LF, int BT, int NT, bool WARP = true, bool LA = WARP,
            int CB = 1, int PW = 1>
  __global__ void __launch_bounds__(NT, 1)
    leaf_chol_inv(unsigned int *A, unsigned int *X, long long *prof)
  {
    static_assert(CB == 1 || LA, "a cluster needs the look-ahead");
    static_assert(PW == 1 || LA, "pivot warps need the look-ahead");
    static_assert(32 * PW < NT, "PW");
    using namespace leaf_detail;
    using K = Tile_Kernels<WL, LF, BT>;
    static_assert(NT >= 2 * BT, "phase B loaders");
    constexpr int WS = WL + 1; // odd stride: rows of Y in distinct banks
    __shared__ u32 Y[BT][WS], V[BT][WS], R[WS];
    __shared__ u32 Dm[WS], T1[WS], T2[WS];
    __shared__ int ytop[BT], yneg[BT], vtop[BT], vneg[BT], rtop;
    __shared__ unsigned long long cend;
    __shared__ u32 Lkk[CB > 1 ? WS : 1]; // l_kk until block 0 stores it
    u32 *const lout = CB > 1 ? Lkk : nullptr;
    __shared__ Piv_Share<WL, PW> pshare;
    constexpr int GB = NT / BT; // lanes per product in phase B (WARP)
    static_assert(!WARP || (GB >= 1 && GB <= 32 && (GB & (GB - 1)) == 0),
                  "NT / BT a power of two <= 32");

    const int tid = threadIdx.x;
    const int tile = blockIdx.x / CB, rank = blockIdx.x % CB;
    const bool lead = rank == 0; // stores L, row k of X, the profile
    u32 *T = A + (size_t)tile * BT * BT * WL;
    u32 *XT = X + (size_t)tile * BT * BT * WL;
    auto at = [&](u32 *M, int i, int j) { return M + (size_t)(i * BT + j) * WL; };
    // the whole tile's threads: a cluster barrier (which orders the blocks'
    // global stores before the others' later loads), or the block's
    auto sync_tile = [&]() {
      if constexpr(CB > 1)
        cooperative_groups::this_cluster().sync();
      else
        __syncthreads();
    };

    for(int e = tid + rank * NT; e < BT * BT; e += NT * CB)
      {
        u32 *x = XT + (size_t)e * WL;
        for(int w = 0; w < WL; ++w)
          x[w] = 0;
        if(e / BT == e % BT)
          x[LF] = 1;
      }
    sync_tile();

    static_assert(!LA || WARP, "look-ahead needs WARP");
    long long cyc[5] = {0, 0, 0, 0, 0}, c0 = 0;
    if(LA)
      {
        if(prof && tid == 0 && lead)
          c0 = clock64();
        if(tid < 32)
          {
            pivot_warp<WL, LF, BT, PW>(at(T, 0, 0), R, &rtop, Dm, T1, T2,
                                       false, lout, &pshare);
            piv_done<WL, PW>(&pshare);
          }
        else if(tid < 32 * PW)
          piv_helper<WL, LF, PW>(&pshare);
        sync_tile();
        if(prof && tid == 0 && lead)
          cyc[0] += clock64() - c0;
      }
    for(int k = 0; k < BT; ++k)
      {
        if(prof && tid == 0 && lead)
          c0 = clock64();
        // ---- A: r = a_kk^-1/2 (thread 0); operands of B loaded meanwhile
        if(LA)
          ;
        else if(WARP && tid < 32)
          pivot_warp<WL, LF, BT>(at(T, k, k), R, &rtop, Dm, T1, T2);
        else if(!WARP && tid == 0)
          pivot_rsqrt<WL, LF, BT>(at(T, k, k), R, &rtop);
        else if(tid >= 32 && tid < 32 + BT)
          {
            const int s = tid - 32;
            if(s != k)
              load_mag<WL>(s < k ? at(XT, k, s) : at(T, s, k), V[s], vtop[s],
                           vneg[s]);
          }
        if(!LA)
          __syncthreads();
        if(prof && tid == 0 && lead)
          {
            const long long c1 = clock64();
            cyc[0] += c1 - c0;
            c0 = c1;
          }
        if(prof && tid == 0 && lead)
          cend = 0;
        // ---- B: row k of X, column k of L
        if(WARP)
          {
            const int s = tid / GB, g = tid % GB;
            if(LA && s != k)
              {
                bool ng;
                const int top = group_load_mag<WL, GB>(
                  s < k ? at(XT, k, s) : at(T, s, k), V[s], ng);
                if(g == 0)
                  {
                    vtop[s] = top;
                    vneg[s] = ng;
                  }
                __syncwarp(group_mask<GB>());
              }
            // with a cluster, the lead block's stores below overwrite the
            // very entries (row k of X, column k of T) that every block has
            // just loaded into V: each thread arrives once its loads are
            // done, and the lead waits for the whole cluster before storing
            // (the others wait before the step's closing cluster barrier).
            // Without this a lagging block could load an entry already
            // overwritten (#1545: S331's nondeterministic Q in the solver,
            // where other streams share the SMs).
            if constexpr(CB > 1)
              {
                __syncwarp();
                asm volatile("barrier.cluster.arrive.release;" ::: "memory");
              }
            if(s == k)
              {
                if(CB > 1 && lead)
                  for(int w = g; w < WL; w += GB)
                    at(T, k, k)[w] = Lkk[w];
                for(int w = g; w < WL; w += GB)
                  Y[s][w] = R[w];
                if(g == 0)
                  {
                    ytop[s] = rtop;
                    yneg[s] = 0;
                  }
              }
            else
              {
                const int top = gmag_mul<WL, LF, GB>(Y[s], R, rtop, V[s], vtop[s], 0);
                if(g == 0)
                  {
                    ytop[s] = top;
                    yneg[s] = vneg[s];
                  }
              }
            // signed store: two's complement of a negative magnitude is ~v + 1,
            // i.e. ~v above the lowest nonzero limb, -v at it, 0 below
            const unsigned mask = group_mask<GB>();
            __syncwarp(mask);
            const bool ng = s != k && vneg[s];
            int low = WL;
            for(int w = g; w < WL; w += GB)
              if(Y[s][w])
                low = min(low, w);
            low = int(__reduce_min_sync(mask, unsigned(low)));
            u32 *dst = s == k ? at(XT, k, k) : s < k ? at(XT, k, s) : at(T, s, k);
            if constexpr(CB > 1)
              if(lead)
                {
                  __syncwarp();
                  asm volatile("barrier.cluster.wait.acquire;" ::: "memory");
                }
            if(lead)
            for(int w = g; w < WL; w += GB)
              {
                const u32 y = Y[s][w];
                dst[w] = !ng ? y : w < low ? 0u : w == low ? 0u - y : ~y;
              }
          }
        else if(tid < BT)
          {
            const int s = tid;
            u32 v[WL];
            if(s == k)
              {
#pragma unroll
                for(int w = 0; w < WL; ++w)
                  v[w] = R[w];
                store_signed<WL>(at(XT, k, k), v, false);
                ytop[s] = rtop;
                yneg[s] = 0;
              }
            else
              {
                mag_mul<WL, LF>(v, R, rtop, V[s], vtop[s]);
                const bool ng = vneg[s] != 0;
                store_signed<WL>(s < k ? at(XT, k, s) : at(T, s, k), v, ng);
                ytop[s] = top_reg<WL>(v);
                yneg[s] = ng;
              }
#pragma unroll
            for(int w = 0; w < WL; ++w)
              Y[s][w] = v[w];
          }
        __syncthreads();
        if(prof && tid == 0 && lead)
          {
            const long long c1 = clock64();
            cyc[1] += c1 - c0;
            c0 = c1;
          }
        // ---- C: T_is -= Y_i Y_s for i > k, 0 <= s <= i
        const int q0 = ((k + 1) * (k + 2)) / 2,
                  ntask = (BT * (BT + 1)) / 2 - q0;
        // with LA, warp 0 takes task (k+1, k+1) (index k+1) and the next
        // pivot; the other warps the rest
        // (with CB > 1, task p in block p mod CB)
        constexpr int PT = LA ? 32 * PW : 0; // the pivot's threads
        const int p0 = (tid - PT) * CB + rank, pst = (NT - PT) * CB,
                  nt2 = LA ? ntask - 1 : ntask;
        if(LA && tid < 32)
          {
            if(k + 1 < BT)
              {
                next_pivot<WL, LF, BT, PW>(at(T, k + 1, k + 1), Y[k + 1],
                                           ytop[k + 1], R, &rtop, Dm, T1, T2,
                                           lout, &pshare);
                piv_done<WL, PW>(&pshare);
              }
            if(prof && tid == 0 && lead)
              cyc[3] += clock64() - c0;
          }
        else if(LA && tid < PT)
          {
            if(k + 1 < BT)
              piv_helper<WL, LF, PW>(&pshare);
          }
        else
        for(int p = p0; p < nt2; p += pst)
          {
            const int q = (LA && p >= k + 1 ? p + 1 : p) + q0;
            int i = int((sqrtf(8.0f * q + 1.0f) - 1.0f) * 0.5f);
            while((i + 1) * (i + 2) / 2 <= q)
              ++i;
            while(i * (i + 1) / 2 > q)
              --i;
            const int s = q - i * (i + 1) / 2;
            u32 v[WL];
            // Y_i = l_ik is an entry of L (|.| <= 1): LF + 1 limbs; Y_s may be a
            // large entry of the inverse
            if(ytop[i] < LF + 1 && ytop[s] < LF + 1)
              mag_mul_small<WL, LF, LF + 1>(v, Y[i], Y[s]);
            else if(ytop[i] < LF + 1)
              mag_mul_small<WL, LF, LF + 1, WL>(v, Y[i], Y[s]);
            else
              mag_mul<WL, LF>(v, Y[i], ytop[i], Y[s], ytop[s]);
            rmw<WL>(s <= k ? at(XT, i, s) : at(T, i, s), v,
                    (yneg[i] ^ yneg[s]) != 0);
          }
        if(prof && (!LA || tid >= PT))
          atomicMax(&cend, (unsigned long long)clock64());
        if constexpr(CB > 1)
          if(!lead)
            {
              __syncwarp();
              asm volatile("barrier.cluster.wait.acquire;" ::: "memory");
            }
        sync_tile();
        if(prof && tid == 0 && lead)
          {
            const long long c1 = clock64();
            cyc[2] += c1 - c0;
            cyc[4] += (long long)cend - c0;
          }
      }
    if(prof && tid == 0 && lead)
      for(int p = 0; p < 5; ++p)
        prof[tile * 5 + p] = cyc[p];
  }

  // leaf_chol_inv<..., CB> on tiles tiles, a cluster of CB blocks each
  template <int WL, int LF, int BT, int NT, int CB, int PW = 1>
  cudaError_t launch_leaf_cluster(unsigned int *A, unsigned int *X,
                                  long long *prof, int tiles, cudaStream_t s)
  {
    cudaLaunchConfig_t cfg = {};
    cfg.gridDim = dim3(unsigned(tiles * CB));
    cfg.blockDim = dim3(NT);
    cfg.stream = s;
    cudaLaunchAttribute a[1];
    a[0].id = cudaLaunchAttributeClusterDimension;
    a[0].val.clusterDim.x = CB;
    a[0].val.clusterDim.y = 1;
    a[0].val.clusterDim.z = 1;
    cfg.attrs = a;
    cfg.numAttrs = 1;
    return cudaLaunchKernelEx(&cfg,
                              leaf_chol_inv<WL, LF, BT, NT, true, true, CB, PW>,
                              A, X, prof);
  }
}

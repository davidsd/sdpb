// sdp_reencode: re-encode an SDP that is already written, without its PMP
// (a new encoding of its polynomial constraints, and an iterate carried into it).
//
// Input: an SDP directory written by pmp2sdp (JSON or binary blocks) whose
// rows are the blocks' values at its sample points, sigma_k R(x_k) (x_k and
// sigma_k from its pmp_info.json: samplePoints and reducedSampleScalings).
// Any SDP written by pmp2sdp qualifies (the default encoding, a two-set
// encoding, or the output of this tool): the rows are the values of the
// block's polynomials, and a polynomial of degree K-1 is determined by them.
//
// With --encodingPointsFile, block j is rewritten at new points y_k with
// scalings w_k, rows w_k R(y_k) by Lagrange interpolation from the rows
// (two_set_encoding.cxx, reencode_dual_constraint_group), with bilinear bases
// orthonormal for sum_k w_k delta_{y_k} and sum_k w_k y_k delta_{y_k}
// (three-term recurrence). Without it the SDP is written again as it is (for
// instance as JSON, with --outputFormat json).
//
// With --iterateIn DIR, the iterate in DIR (SDPB's text format: x_j.txt,
// X_matrix_<2j+parity>.txt, Y_matrix_..., y.txt) is carried to the new
// encoding and written to --iterateOut:
//   u'_{e,k} = (1/w_k) sum_l u_{e,l} sigma_l l'_k(x_l)     (l'_k: Lagrange
//                                                          polynomials of y)
//   X' = (1 (x) M_p) X (1 (x) M_p)^T,  Y' = (1 (x) M_p^-T) Y (1 (x) M_p^-1)
//   y' = y
// with q' = M_p q the new bilinear basis polynomials of parity p in terms of
// the old.  Since the new bases are orthonormal for the new measure,
// M_p^-1 = C^T with C[a][m] = sum_k w_k^(p) q'_a(y_k) q_m(y_k), and M_p is
// C^-T (Gaussian elimination).  The checks printed can fail: M_p q = q' at
// every new point, and X' = sum u' A' on the diagonal blocks.
//
// Precision: everything runs at --workingPrecision (default --precision plus
// 384 bits); the output is truncated to --precision.  The rows at the new
// points lose digits to cancellation (printed, as in pmp2sdp
// --encodingPoints).
//
// Written bases: the input's bilinear bases are
// projected onto sqrt(s) x polynomials of degree < e before anything here
// evaluates them away from their points (project_bases_to_polynomials).
// Bases written with fewer digits than that evaluation needs (e.g. 70
// digits, against an amplification of ~1e68 in the new measure's norm at
// new points, 1e230+ unweighted) no longer
// break the carry; the carried iterate is then as feasible as the written
// program allows (the projection moves its A_k by 10^-D relative).

#include "sdpb_util/test_hooks.hxx"
#include "pmp2sdp/Dual_Constraint_Group.hxx"
#include "pmp2sdp/Block_File_Format.hxx"
#include "sdp_solve/SDP/read_block_data/Block_Data_Parse_Result.hxx"
#include "sdpb_util/Environment.hxx"
#include "sdpb_util/Boost_Float.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/ostream/set_stream_precision.hxx"

#include <El.hpp>

#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <rapidjson/ostreamwrapper.h>
#include <rapidjson/writer.h>

#include <boost/program_options.hpp>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <thread>
#include <pthread.h>
#include <sched.h>
#include <exception>

namespace fs = std::filesystem;
namespace po = boost::program_options;

// pmp2sdp_lib
size_t
write_control_json(std::ostream &output_stream, const size_t &num_blocks,
                   const std::vector<std::string> &command_arguments);
void write_objectives_json(std::ostream &output_stream,
                           const El::BigFloat &objective_const,
                           const std::vector<El::BigFloat> &dual_objective_b);
void write_normalization_json(std::ostream &output_stream,
                              const std::vector<El::BigFloat> &normalization);
void write_block_info_json(std::ostream &output_stream,
                           const Dual_Constraint_Group &group);
void write_block_data(std::ostream &output_stream,
                      const Dual_Constraint_Group &group,
                      Block_File_Format format);
void set_block_data_output_precision(mp_bitcnt_t precision);
El::Matrix<El::BigFloat>
lagrange_matrix(const std::vector<El::BigFloat> &x,
                const std::vector<El::BigFloat> &y);
std::array<El::Matrix<El::BigFloat>, 2> sample_bilinear_basis_by_recurrence(
  const std::array<size_t, 2> &basis_sizes,
  const std::vector<El::BigFloat> &sample_points,
  const std::vector<El::BigFloat> &sample_scalings);
// sdp_solve (SDP_Block_Data.cxx)
Block_Data_Parse_Result
parse_block_data(std::istream &block_stream, Block_File_Format format);

namespace
{
  using Clock = std::chrono::steady_clock;
  double seconds_since(const Clock::time_point &t)
  {
    return std::chrono::duration<double>(Clock::now() - t).count();
  }

  rapidjson::Document read_json(const fs::path &path)
  {
    std::ifstream input(path);
    ASSERT(input.good(), "Cannot open ", path);
    rapidjson::IStreamWrapper wrapper(input);
    rapidjson::Document document;
    document.ParseStream<rapidjson::kParseNumbersAsStringsFlag>(wrapper);
    ASSERT(!document.HasParseError(), "JSON parse error in ", path,
           " at offset ", document.GetErrorOffset());
    return document;
  }

  El::BigFloat to_BigFloat(const rapidjson::Value &value)
  {
    ASSERT(value.IsString(), "expected a number or a string");
    return El::BigFloat(
      std::string(value.GetString(), value.GetStringLength()));
  }

  std::vector<El::BigFloat> to_vector(const rapidjson::Value &value)
  {
    ASSERT(value.IsArray());
    std::vector<El::BigFloat> result;
    for(const auto &element : value.GetArray())
      result.push_back(to_BigFloat(element));
    return result;
  }

  // SDPB's text format: "rows cols" then the entries, row-major.
  El::Matrix<El::BigFloat> read_text_matrix(const fs::path &path)
  {
    std::ifstream input(path);
    ASSERT(input.good(), "Cannot open ", path);
    size_t rows, cols;
    input >> rows >> cols;
    El::Matrix<El::BigFloat> m(rows, cols);
    std::string s;
    for(size_t i = 0; i < rows; ++i)
      for(size_t j = 0; j < cols; ++j)
        {
          input >> s;
          ASSERT(input.good() || input.eof(), "short file ", path);
          m.Set(i, j, El::BigFloat(s));
        }
    return m;
  }

  void write_text_matrix(const fs::path &path,
                         const El::Matrix<El::BigFloat> &m)
  {
    std::ofstream output(path);
    set_stream_precision(output);
    output << m.Height() << " " << m.Width() << "\n";
    for(El::Int i = 0; i < m.Height(); ++i)
      for(El::Int j = 0; j < m.Width(); ++j)
        output << m.CRef(i, j) << "\n";
    ASSERT(output.good(), "Error writing ", path);
  }

  double log10_abs(const El::BigFloat &x)
  {
    if(x == El::BigFloat(0))
      return -1e300;
    return static_cast<double>(log10(to_Boost_Float(El::Abs(x))));
  }

  // Threads, and BigFloat kernels without El's temporaries.
  // g_threads (--threads; default 1) threads per rank
  // run the heavy loops of a block; every thread computes whole entries in
  // the same order as one thread would, so the results do not depend on it.
  int g_threads = 1;
  // the CPUs the job may use on this node (the cgroup's), for the worker
  // threads: a launcher that binds each rank to one core would otherwise
  // put all of a rank's threads on that core
  cpu_set_t g_wide_mask;
  bool g_widen = false;
  // the permitted CPUs: ask for all, read back what the kernel allows
  // (sched_setaffinity intersects with the cpuset), restore
  int permitted_cpus()
  {
    cpu_set_t saved, all, got;
    if(sched_getaffinity(0, sizeof saved, &saved) != 0)
      return 1;
    CPU_ZERO(&all);
    for(int c = 0; c < CPU_SETSIZE; ++c)
      CPU_SET(c, &all);
    int n = CPU_COUNT(&saved);
    if(sched_setaffinity(0, sizeof all, &all) == 0
       && sched_getaffinity(0, sizeof got, &got) == 0)
      {
        n = CPU_COUNT(&got);
        g_wide_mask = got;
        g_widen = true;
      }
    sched_setaffinity(0, sizeof saved, &saved);
    return std::max(1, n);
  }
  template <class F> void parallel_for(const size_t n, F &&f)
  {
    const size_t T = std::min<size_t>(std::max(1, g_threads), std::max<size_t>(n, 1));
    if(T <= 1)
      {
        f(size_t(0), n, size_t(0));
        return;
      }
    std::vector<std::thread> pool;
    std::vector<std::exception_ptr> err(T);
    for(size_t t = 0; t < T; ++t)
      pool.emplace_back([&, t] {
        if(g_widen)
          pthread_setaffinity_np(pthread_self(), sizeof g_wide_mask, &g_wide_mask);
        try
          {
            f(n * t / T, n * (t + 1) / T, t);
          }
        catch(...)
          {
            err[t] = std::current_exception();
          }
      });
    for(auto &th : pool)
      th.join();
    for(auto &e : err)
      if(e)
        std::rethrow_exception(e);
  }

  // an mpf temporary at the default precision (El's)
  struct Mpf_Tmp
  {
    mpf_t t;
    Mpf_Tmp() { mpf_init2(t, El::gmp::Precision()); }
    ~Mpf_Tmp() { mpf_clear(t); }
    Mpf_Tmp(const Mpf_Tmp &) = delete;
    Mpf_Tmp &operator=(const Mpf_Tmp &) = delete;
  };
  // acc += a b, as El's acc += a * b (the same two roundings)
  inline void addmul(El::BigFloat &acc, const El::BigFloat &a,
                     const El::BigFloat &b, mpf_t tmp)
  {
    mpf_mul(tmp, a.gmp_float.get_mpf_t(), b.gmp_float.get_mpf_t());
    mpf_add(acc.gmp_float.get_mpf_t(), acc.gmp_float.get_mpf_t(), tmp);
  }
  inline bool is_zero(const El::BigFloat &a)
  {
    return mpf_sgn(a.gmp_float.get_mpf_t()) == 0;
  }

  // C = A B, columns of C split over the threads; C(i, q) = sum_k A(i, k)
  // B(k, q), summed in k order from 0 (as El's Gemm on one rank)
  El::Matrix<El::BigFloat> gemm(const El::Matrix<El::BigFloat> &A,
                                const El::Matrix<El::BigFloat> &B)
  {
    const El::Int a = A.Height(), K = A.Width(), b = B.Width();
    ASSERT_EQUAL(B.Height(), K);
    El::Matrix<El::BigFloat> C(a, b);
    El::Zero(C);
    parallel_for(b, [&](size_t q0, size_t q1, size_t) {
      Mpf_Tmp tmp;
      for(size_t q = q0; q < q1; ++q)
        for(El::Int k = 0; k < K; ++k)
          {
            const El::BigFloat &bk = B.CRef(k, q);
            if(is_zero(bk))
              continue;
            for(El::Int i = 0; i < a; ++i)
              addmul(C.Ref(i, q), A.CRef(i, k), bk, tmp.t);
          }
    });
    return C;
  }

  // C = A B^T, as El's Gemm NT (for each (i, j): l ascending from 0)
  El::Matrix<El::BigFloat> gemm_nt(const El::Matrix<El::BigFloat> &A,
                                   const El::Matrix<El::BigFloat> &B)
  {
    const El::Int a = A.Height(), K = A.Width(), b = B.Height();
    ASSERT_EQUAL(B.Width(), K);
    El::Matrix<El::BigFloat> C(a, b);
    El::Zero(C);
    parallel_for(b, [&](size_t q0, size_t q1, size_t) {
      Mpf_Tmp tmp;
      for(size_t q = q0; q < q1; ++q)
        for(El::Int k = 0; k < K; ++k)
          {
            const El::BigFloat &bk = B.CRef(q, k);
            if(is_zero(bk))
              continue;
            for(El::Int i = 0; i < a; ++i)
              addmul(C.Ref(i, q), A.CRef(i, k), bk, tmp.t);
          }
    });
    return C;
  }

  // Solve A X = B in place (A square, Gaussian elimination with partial
  // pivoting); returns X.
  El::Matrix<El::BigFloat> solve(El::Matrix<El::BigFloat> A,
                                 El::Matrix<El::BigFloat> B)
  {
    const El::Int n = A.Height();
    ASSERT_EQUAL(A.Width(), n);
    ASSERT_EQUAL(B.Height(), n);
    for(El::Int k = 0; k < n; ++k)
      {
        El::Int p = k;
        for(El::Int i = k + 1; i < n; ++i)
          if(El::Abs(A.CRef(i, k)) > El::Abs(A.CRef(p, k)))
            p = i;
        ASSERT(A.CRef(p, k) != El::BigFloat(0), "singular matrix");
        if(p != k)
          {
            for(El::Int j = 0; j < n; ++j)
              {
                El::BigFloat t = A.CRef(k, j);
                A.Set(k, j, A.CRef(p, j));
                A.Set(p, j, t);
              }
            for(El::Int j = 0; j < B.Width(); ++j)
              {
                El::BigFloat t = B.CRef(k, j);
                B.Set(k, j, B.CRef(p, j));
                B.Set(p, j, t);
              }
          }
        const El::BigFloat inv = 1 / A.CRef(k, k);
        // A(i, j) -= f A(k, j) in place (mpf_mul into a temporary,
        // mpf_sub: El's two roundings, without its allocations), the rows
        // split over the threads: the same numbers as before
        parallel_for(n - k - 1, [&](size_t r0, size_t r1, size_t) {
          Mpf_Tmp tmp;
          for(El::Int i = k + 1 + r0; i < k + 1 + static_cast<El::Int>(r1); ++i)
            {
              const El::BigFloat f = A.CRef(i, k) * inv;
              if(f == El::BigFloat(0))
                continue;
              for(El::Int j = k; j < n; ++j)
                {
                  mpf_mul(tmp.t, f.gmp_float.get_mpf_t(), A.CRef(k, j).gmp_float.get_mpf_t());
                  mpf_sub(A.Ref(i, j).gmp_float.get_mpf_t(), A.Ref(i, j).gmp_float.get_mpf_t(), tmp.t);
                }
              for(El::Int j = 0; j < B.Width(); ++j)
                {
                  mpf_mul(tmp.t, f.gmp_float.get_mpf_t(), B.CRef(k, j).gmp_float.get_mpf_t());
                  mpf_sub(B.Ref(i, j).gmp_float.get_mpf_t(), B.Ref(i, j).gmp_float.get_mpf_t(), tmp.t);
                }
            }
        });
      }
    for(El::Int k = n - 1; k >= 0; --k)
      for(El::Int j = 0; j < B.Width(); ++j)
        {
          El::BigFloat s = B.CRef(k, j);
          for(El::Int l = k + 1; l < n; ++l)
            s -= A.CRef(k, l) * B.CRef(l, j);
          B.Set(k, j, s / A.CRef(k, k));
        }
    return B;
  }


  // (1 (x) T) Z (1 (x) T)^T for Z made of m x m blocks of size e
  El::Matrix<El::BigFloat>
  congruence(const El::Matrix<El::BigFloat> &T,
             const El::Matrix<El::BigFloat> &Z, const size_t m)
  {
    const El::Int e = T.Height();
    ASSERT_EQUAL(Z.Height(), static_cast<El::Int>(m) * e);
    El::Matrix<El::BigFloat> out(Z.Height(), Z.Width()), tmp, res;
    for(size_t a = 0; a < m; ++a)
      for(size_t b = 0; b < m; ++b)
        {
          El::Matrix<El::BigFloat> blk(e, e);
          for(El::Int i = 0; i < e; ++i)
            for(El::Int j = 0; j < e; ++j)
              blk.Set(i, j, Z.CRef(a * e + i, b * e + j));
          // El's NN and NT order, in place, threads
          tmp = gemm(T, blk);
          res = gemm_nt(tmp, T);
          for(El::Int i = 0; i < e; ++i)
            for(El::Int j = 0; j < e; ++j)
              out.Set(a * e + i, b * e + j, res.CRef(i, j));
        }
    return out;
  }

  struct Points
  {
    std::vector<El::BigFloat> points, scalings;
  };

  // Per block: samplePoints and sampleScalings, from a PMP-like object
  // (PositiveMatrixWithPrefactorArray) or an array (pmp_info.json-like).
  std::vector<std::optional<Points>>
  read_points(const fs::path &path, const size_t num_blocks)
  {
    const auto d = read_json(path);
    const rapidjson::Value *array = &d;
    if(d.IsObject())
      {
        ASSERT(d.HasMember("PositiveMatrixWithPrefactorArray"), path);
        array = &d["PositiveMatrixWithPrefactorArray"];
      }
    ASSERT(array->IsArray(), path);
    ASSERT_EQUAL(array->Size(), num_blocks,
                 "--encodingPointsFile: one entry per block (null keeps a "
                 "block's points)");
    std::vector<std::optional<Points>> out(num_blocks);
    for(size_t j = 0; j < num_blocks; ++j)
      {
        const auto &b = (*array)[j];
        if(b.IsNull())
          continue;
        ASSERT(b.HasMember("samplePoints") && b.HasMember("sampleScalings"),
               "--encodingPointsFile: block ", j,
               " needs samplePoints and sampleScalings");
        out[j] = Points{to_vector(b["samplePoints"]),
                        to_vector(b["sampleScalings"])};
      }
    return out;
  }

  void truncate(El::Matrix<El::BigFloat> &m, mp_bitcnt_t p)
  {
    for(El::Int j = 0; j < m.Width(); ++j)
      for(El::Int i = 0; i < m.Height(); ++i)
        m.Ref(i, j).SetPrecision(p);
  }
  void truncate(std::vector<El::BigFloat> &v, mp_bitcnt_t p)
  {
    for(auto &x : v)
      x.SetPrecision(p);
  }

  std::string to_string(const El::BigFloat &x)
  {
    std::ostringstream os;
    set_stream_precision(os);
    os << x;
    return os.str();
  }

  // q(x_k) = V(m, k) / sqrt(s_k), s_k = sigma_k (even) or sigma_k x_k (odd)
  std::vector<El::BigFloat>
  sqrt_weights(const std::vector<El::BigFloat> &x,
               const std::vector<El::BigFloat> &sigma, const size_t parity,
               const size_t j)
  {
    std::vector<El::BigFloat> sq(x.size());
    for(size_t k = 0; k < x.size(); ++k)
      {
        El::BigFloat s = sigma[k];
        if(parity == 1)
          s *= x[k];
        ASSERT(s > El::BigFloat(0), "a point at x = 0 in the odd basis",
               DEBUG_STRING(j));
        sq[k] = El::Sqrt(s);
      }
    return sq;
  }

  // The basis change from bases V (rows: polynomials, values sqrt(s) q at
  // points x, scalings sigma) to bases V2 (at points y, scalings w):
  // q2 = M q.  L(k, l) = l_l(y_k) for the Lagrange polynomials l_l of x.
  // Since q2 is orthonormal for sum_k s'_k delta_{y_k},
  // C = M^-T, C[a][m] = sum_k s'_k q2_a(y_k) q_m(y_k).  Returns M, C and
  // the check log10 max_m |M q(y) - q2(y)| / max |q2(y)| (rows m).
  // In general (an untouched block keeps the
  // input's bases, which need not be orthonormal for its measure):
  // with G = V2 V2^T (= 1 when q2 is orthonormal) and D the overlap above,
  // C = G^-1 D and M = C^-T = G D^-T.
  struct Basis_Change
  {
    El::Matrix<El::BigFloat> M, C;
    double check = -1e300;
    // The same residual in the new orthonormal
    // frame, max_{m,k} sqrt(s'_k) |M q(y_k) - q2(y_k)| (the rows of V2 have
    // norm ~1), i.e. the error the carried X', Y' see; the unweighted check
    // above divides by max_k |q2(y_k)|, which near a pinch (s'_k ~ 1/mu) is
    // set by other points, and fails at clustered points while the carry
    // holds
    double check_w = -1e300;
  };
  Basis_Change
  basis_change(const El::Matrix<El::BigFloat> &V,
               const std::vector<El::BigFloat> &x,
               const std::vector<El::BigFloat> &sigma,
               const El::Matrix<El::BigFloat> &V2,
               const std::vector<El::BigFloat> &y,
               const std::vector<El::BigFloat> &w,
               const El::Matrix<El::BigFloat> &L, const size_t parity,
               const size_t j)
  {
    Basis_Change r;
    const El::Int e = V.Height();
    const size_t K = x.size();
    const auto sx = sqrt_weights(x, sigma, parity, j);
    const auto sy = sqrt_weights(y, w, parity, j);
    El::Matrix<El::BigFloat> q_old_x(e, K), q_old_y, q_new_y(e, K);
    for(El::Int m = 0; m < e; ++m)
      for(size_t l = 0; l < K; ++l)
        q_old_x.Set(m, l, V.CRef(m, l) / sx[l]);
    El::Gemm(El::NORMAL, El::TRANSPOSE, El::BigFloat(1), q_old_x, L, q_old_y);
    for(El::Int m = 0; m < e; ++m)
      for(size_t k = 0; k < K; ++k)
        q_new_y.Set(m, k, V2.CRef(m, k) / sy[k]);
    r.C.Resize(e, e);
    for(El::Int a = 0; a < e; ++a)
      for(El::Int m = 0; m < e; ++m)
        {
          El::BigFloat s = 0;
          for(size_t k = 0; k < K; ++k)
            s += V2.CRef(a, k) * sy[k] * q_old_y.CRef(m, k);
          r.C.Set(a, m, s);
        }
    {
      El::Matrix<El::BigFloat> G(e, e);
      for(El::Int a = 0; a < e; ++a)
        for(El::Int b = 0; b < e; ++b)
          {
            El::BigFloat s = 0;
            for(size_t k = 0; k < K; ++k)
              s += V2.CRef(a, k) * V2.CRef(b, k);
            G.Set(a, b, s);
          }
      r.C = solve(G, r.C); // C = G^-1 D
    }
    El::Matrix<El::BigFloat> CT, I;
    El::Transpose(r.C, CT);
    El::Identity(I, e, e);
    r.M = solve(CT, I); // M = C^-T
    El::Matrix<El::BigFloat> R;
    El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(1), r.M, q_old_y, R);
    for(El::Int m = 0; m < e; ++m)
      {
        El::BigFloat rmax = 0, nmax = 0;
        for(size_t k = 0; k < K; ++k)
          {
            rmax = std::max(rmax, El::Abs(R.CRef(m, k) - q_new_y.CRef(m, k)));
            nmax = std::max(nmax, El::Abs(q_new_y.CRef(m, k)));
          }
        if(rmax != El::BigFloat(0))
          r.check = std::max(r.check, log10_abs(rmax) - log10_abs(nmax));
        El::BigFloat wmax = 0;
        for(size_t k = 0; k < K; ++k)
          wmax = std::max(wmax, sy[k] * El::Abs(R.CRef(m, k) - q_new_y.CRef(m, k)));
        if(wmax != El::BigFloat(0))
          r.check_w = std::max(r.check_w, log10_abs(wmax));
      }
    return r;
  }

  // a block's written bilinear bases, projected onto the space they
  // must lie in, sqrt(s_k) times polynomials of degree < e (s_k = sigma_k
  // x_k^parity), before anything evaluates them away from their points.
  // Every step here that leaves the points (basis_change's q(y), the
  // rank-one samples' q(x_i), the greedy) interpolates the values V/sqrt(s)
  // with the K Lagrange polynomials, i.e. as a polynomial of degree K-1.
  // That is the bases' polynomial only if the written values are exact: a
  // basis written at D digits is off by 10^-D in the directions of degree
  // >= e, and the Lagrange polynomials at the new points amplify those by
  // ~10^68 in the new measure's norm on a large problem (10^230+
  // unweighted: with bases written at 70 digits a re-encode
  // printed "M q = q'" 1e197, weighted 1e-0.2, and the carried iterate had
  // D-err 1.24). The projection is V P^T P, P the orthonormal bases of the
  // same measure by the recurrence (pmp2sdp's two-set encoding's), which
  // span the same polynomials: exact bases are unchanged (to the working
  // precision), rounded ones become the polynomials they round. Returns
  // log10 max |V - V P^T P| / max |V| over the parities; bases further than
  // 1e-10 from the polynomials are not of this form (the carry assumes it),
  // and are left as they are.
  double project_bases_to_polynomials(
    std::array<El::Matrix<El::BigFloat>, 2> &bases,
    const std::vector<El::BigFloat> &x, const std::vector<El::BigFloat> &sigma)
  {
    const std::array<size_t, 2> sizes{static_cast<size_t>(bases[0].Height()),
                                      static_cast<size_t>(bases[1].Height())};
    for(size_t parity = 0; parity < 2; ++parity)
      if(sizes[parity] > 0)
        ASSERT_EQUAL(static_cast<size_t>(bases[parity].Width()), x.size());
    const auto P = sample_bilinear_basis_by_recurrence(sizes, x, sigma);
    double worst = -1e300;
    std::array<El::Matrix<El::BigFloat>, 2> projected;
    for(size_t parity = 0; parity < 2; ++parity)
      {
        if(sizes[parity] == 0)
          continue;
        const auto &V = bases[parity];
        El::Matrix<El::BigFloat> G, Vp;
        El::Gemm(El::NORMAL, El::TRANSPOSE, El::BigFloat(1), V, P[parity], G);
        El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(1), G, P[parity], Vp);
        El::BigFloat dmax = 0, vmax = 0;
        for(El::Int m = 0; m < V.Height(); ++m)
          for(El::Int k = 0; k < V.Width(); ++k)
            {
              dmax = std::max(dmax, El::Abs(V.CRef(m, k) - Vp.CRef(m, k)));
              vmax = std::max(vmax, El::Abs(V.CRef(m, k)));
            }
        if(dmax != El::BigFloat(0) && vmax != El::BigFloat(0))
          worst = std::max(worst, log10_abs(dmax) - log10_abs(vmax));
        projected[parity] = std::move(Vp);
      }
    if(worst <= -10)
      for(size_t parity = 0; parity < 2; ++parity)
        if(sizes[parity] > 0)
          bases[parity] = std::move(projected[parity]);
    return worst;
  }

}

// The tool, with the command line's arguments (args[0] is the program name,
// as argv[0]; it is only written to control.json). Errors throw.
static void sdp_reencode_run(const std::vector<std::string> &args)
{
  fs::path input, output, points_file, iterate_in, iterate_out;
  std::string threads_opt;
  mp_bitcnt_t precision = 0, working_precision = 0;
  std::string format_string;
  po::options_description options("sdp_reencode options");
  options.add_options()("help,h", "Show this help message and exit.")(
    "input,i", po::value<fs::path>(&input)->required(),
    "SDP directory (pmp2sdp's output, with pmp_info.json)")(
    "output,o", po::value<fs::path>(&output)->required(),
    "Output SDP directory")(
    "precision", po::value<mp_bitcnt_t>(&precision)->required(),
    "Precision (bits) of the written SDP")(
    "workingPrecision", po::value<mp_bitcnt_t>(&working_precision),
    "Working precision (bits); default --precision + 384. A binary "
    "input must have been written at this precision.")(
    "outputFormat",
    po::value<std::string>(&format_string)->default_value("bin"),
    "bin or json")(
    "encodingPointsFile", po::value<fs::path>(&points_file),
    "Per-block samplePoints and sampleScalings (PMP-like object or "
    "array; null keeps a block)")(
    "iterateIn", po::value<fs::path>(&iterate_in),
    "An iterate of the input SDP in SDPB's text format, to carry over")(
    "iterateOut", po::value<fs::path>(&iterate_out),
    "Where the carried iterate is written")(
    "threads", po::value<std::string>(&threads_opt),
    "Threads per rank for a block's heavy loops: a number, or "
    "auto (each rank gets threads in proportion to its blocks' rows^2 "
    "among the ranks of its node, out of the CPUs the job may use "
    "there); default 1. The output does not "
    "depend on it. Ranks that have finished wait without spinning, and "
    "the threads may run on any of the job's CPUs of the node");
  po::variables_map vm;
  po::store(po::command_line_parser(
              std::vector<std::string>(
                args.begin() + std::min<size_t>(1, args.size()), args.end()))
              .options(options)
              .run(),
            vm);
  if(vm.count("help"))
    {
      if(El::mpi::Rank() == 0)
        std::cout << options << "\n";
      return;
    }
  po::notify(vm);
  if(working_precision == 0)
    working_precision = precision + 384;
  ASSERT(working_precision >= precision);
  ASSERT(iterate_in.empty() == iterate_out.empty(),
         "--iterateIn and --iterateOut go together");
  Environment::set_precision(working_precision);
  if(threads_opt.empty())
    threads_opt = "1";
  const bool threads_auto = threads_opt == "auto";
  g_threads = threads_auto ? 1 : std::max(1, std::atoi(threads_opt.c_str()));
  if(g_threads > 1 || threads_auto)
    permitted_cpus(); // the worker threads' mask
  const Block_File_Format out_format = format_string == "json"
                                         ? Block_File_Format::json
                                         : Block_File_Format::bin;
  ASSERT(format_string == "json" || format_string == "bin");

  const int rank = El::mpi::Rank(), num_procs = El::mpi::Size();
  const auto t_start = Clock::now();
  double t_read = 0, t_points = 0, t_carry = 0, t_write = 0;

  const auto control = read_json(input / "control.json");
  const size_t num_blocks = std::stoul(control["num_blocks"].GetString());
  const auto pmp_info = read_json(input / "pmp_info.json");
  ASSERT(pmp_info.IsArray() && pmp_info.Size() == num_blocks);
  const auto objectives = read_json(input / "objectives.json");
  const El::BigFloat objective_const = to_BigFloat(objectives["constant"]);
  std::vector<El::BigFloat> b = to_vector(objectives["b"]);
  const size_t N = b.size();
  std::optional<std::vector<El::BigFloat>> normalization;
  if(fs::exists(input / "normalization.json"))
    normalization
      = to_vector(read_json(input / "normalization.json")["normalization"]);

  // Blocks to ranks by estimated cost (rows^2), largest first, each
  // to the least loaded rank (ties: the lowest): round-robin put two 5x5
  // blocks on one rank of a large problem, doubling the
  // wall. Every rank computes the same assignment; blocks are independent,
  // so the output does not depend on it.
  std::vector<size_t> my_blocks;
  double w = 0; // this rank's estimated work
  {
    std::vector<double> cost(num_blocks);
    for(size_t j = 0; j < num_blocks; ++j)
      {
        const double d = std::stod(pmp_info[j]["dim"].GetString()),
                     K = pmp_info[j]["samplePoints"].Size(),
                     r = K * d * (d + 1) / 2;
        cost[j] = r * r;
      }
    std::vector<size_t> order(num_blocks);
    for(size_t j = 0; j < num_blocks; ++j)
      order[j] = j;
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return cost[a] > cost[b]; });
    std::vector<double> load(num_procs, 0);
    for(const size_t j : order)
      {
        const size_t r
          = std::min_element(load.begin(), load.end()) - load.begin();
        load[r] += cost[j];
        if(static_cast<int>(r) == rank)
          my_blocks.push_back(j);
      }
    std::sort(my_blocks.begin(), my_blocks.end());
    for(const size_t j : my_blocks)
      w += cost[j];
  }
  if(threads_auto)
    {
      // this rank's work against its node's
      MPI_Comm node;
      MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0,
                          MPI_INFO_NULL, &node);
      double wn = 0;
      MPI_Allreduce(&w, &wn, 1, MPI_DOUBLE, MPI_SUM, node);
      MPI_Comm_free(&node);
      const int cpus = permitted_cpus();
      g_threads = std::max(
        1, std::min(cpus, static_cast<int>(
                            std::lround(wn > 0 ? cpus * w / wn : 1))));
    }
  std::vector<std::optional<Points>> new_points(num_blocks);
  if(!points_file.empty())
    new_points = read_points(points_file, num_blocks);

  fs::create_directories(output);
  if(!iterate_out.empty())
    fs::create_directories(iterate_out);

  double digits_lost_points = 0, worst_basis_check = -1e300,
         worst_X_check = -1e300, worst_basis_check_w = -1e300;
  // How far the input's written bases were from sqrt(s) x polynomials, and
  // how many were not of that form
  double worst_input_bases = -1e300, bases_not_polynomial = 0;
  for(const size_t j : my_blocks)
    {
      auto t = Clock::now();
      const auto &info = pmp_info[j];
      const size_t dim = std::stoul(info["dim"].GetString());
      const auto x = to_vector(info["samplePoints"]);
      const auto sigma = to_vector(info["reducedSampleScalings"]);
      const size_t K = x.size();
      Block_File_Format in_format = Block_File_Format::json;
      fs::path data_path = input / El::BuildString("block_data_", j, ".json");
      if(!fs::exists(data_path))
        {
          in_format = Block_File_Format::bin;
          data_path = input / El::BuildString("block_data_", j, ".bin");
        }
      Block_Data_Parse_Result parsed;
      {
        std::ifstream stream(data_path, std::ios::binary);
        ASSERT(stream.good(), "Cannot open ", data_path);
        parsed = parse_block_data(stream, in_format);
      }
      Dual_Constraint_Group group;
      group.block_index = j;
      group.dim = dim;
      group.num_points = K;
      group.constraint_matrix = std::move(parsed.B);
      group.constraint_constants = std::move(parsed.c);
      group.bilinear_bases[0] = std::move(parsed.bilinear_bases_even);
      group.bilinear_bases[1] = std::move(parsed.bilinear_bases_odd);
      // The written bases onto the polynomials they stand for
      {
        const double off
          = project_bases_to_polynomials(group.bilinear_bases, x, sigma);
        worst_input_bases = std::max(worst_input_bases, off);
        if(off > -10)
          bases_not_polynomial += 1;
      }
      const size_t rows = group.constraint_constants.size();
      ASSERT_EQUAL(rows, K * dim * (dim + 1) / 2);
      ASSERT_EQUAL(group.constraint_matrix.Width(), static_cast<El::Int>(N));
      t_read += seconds_since(t);

      // the new points
      t = Clock::now();
      const std::array<El::Matrix<El::BigFloat>, 2> old_bases
        = group.bilinear_bases;
      const std::array<size_t, 2> basis_sizes{
        static_cast<size_t>(old_bases[0].Height()),
        static_cast<size_t>(old_bases[1].Height())};
      std::vector<El::BigFloat> y_pts = x, w = sigma;
      if(new_points[j].has_value())
        {
          y_pts = new_points[j]->points;
          w = new_points[j]->scalings;
          ASSERT_EQUAL(y_pts.size(), K, DEBUG_STRING(j));
          ASSERT_EQUAL(w.size(), K, DEBUG_STRING(j));
          for(size_t k = 0; k < K; ++k)
            ASSERT(w[k] > El::BigFloat(0) && y_pts[k] >= El::BigFloat(0),
                   "points must be >= 0 and scalings > 0", DEBUG_STRING(j),
                   DEBUG_STRING(k));
          const double lost = reencode_dual_constraint_group(
            group, x, sigma, y_pts, w, basis_sizes);
          digits_lost_points = std::max(digits_lost_points, lost);
        }
      t_points += seconds_since(t);

      // the iterate
      t = Clock::now();
      if(!iterate_in.empty())
        {
          const size_t num_entries = dim * (dim + 1) / 2;
          const auto Lback = lagrange_matrix(y_pts, x); // (l, k) = l'_k(x_l)
          // M_p (q' = M_p q) and C_p = M_p^-T
          std::array<El::Matrix<El::BigFloat>, 2> Mps, Cs;
          for(size_t parity = 0; parity < 2; ++parity)
            {
              const El::Int e = old_bases[parity].Height();
              if(e == 0)
                continue;
              const auto L = lagrange_matrix(x, y_pts); // (k, l) = l_l(y_k)
              auto bc = basis_change(old_bases[parity], x, sigma,
                                     group.bilinear_bases[parity], y_pts, w,
                                     L, parity, j);
              worst_basis_check = std::max(worst_basis_check, bc.check);
              worst_basis_check_w = std::max(worst_basis_check_w, bc.check_w);
              Mps[parity] = bc.M;
              Cs[parity] = bc.C;
            }
          const auto &src = iterate_in;
          const auto &dst = iterate_out;
          // u'_{e,k} = (1/w_k) sum_l u_{e,l} sigma_l l'_k(x_l)
          const auto xvec
            = read_text_matrix(src / El::BuildString("x_", j, ".txt"));
          ASSERT_EQUAL(xvec.Height(), static_cast<El::Int>(rows));
          El::Matrix<El::BigFloat> xnew(rows, 1);
          for(size_t e = 0; e < num_entries; ++e)
            for(size_t k = 0; k < K; ++k)
              {
                El::BigFloat s = 0;
                for(size_t l = 0; l < K; ++l)
                  s += xvec.CRef(e * K + l, 0) * sigma[l] * Lback.CRef(l, k);
                xnew.Set(e * K + k, 0, s / w[k]);
              }
          write_text_matrix(dst / El::BuildString("x_", j, ".txt"), xnew);
          for(size_t parity = 0; parity < 2; ++parity)
            {
              const auto ix = 2 * j + parity;
              const El::Int e = old_bases[parity].Height();
              if(e == 0)
                {
                  // an empty basis: SDPB writes no matrix, or an empty one
                  for(const char *name : {"X_matrix_", "Y_matrix_"})
                    {
                      const auto f = src / El::BuildString(name, ix, ".txt");
                      if(fs::exists(f))
                        fs::copy_file(f,
                                      dst / El::BuildString(name, ix, ".txt"),
                                      fs::copy_options::overwrite_existing);
                    }
                  continue;
                }
              const auto X = read_text_matrix(
                src / El::BuildString("X_matrix_", ix, ".txt"));
              const auto Y = read_text_matrix(
                src / El::BuildString("Y_matrix_", ix, ".txt"));
              const auto Xn = congruence(Mps[parity], X, dim);
              const auto Yn = congruence(Cs[parity], Y, dim);
              write_text_matrix(
                dst / El::BuildString("X_matrix_", ix, ".txt"), Xn);
              write_text_matrix(
                dst / El::BuildString("Y_matrix_", ix, ".txt"), Yn);
              // check X' = sum_k u'_k A'_k on its diagonal blocks (holds for
              // a primal feasible iterate)
              const auto &V2 = group.bilinear_bases[parity];
              for(size_t r = 0; r < dim; ++r)
                {
                  const size_t ent = r * (r + 1) / 2 + r;
                  El::BigFloat emax = 0, xmax = 0;
                  for(El::Int a = 0; a < e; ++a)
                    for(El::Int c = 0; c < e; ++c)
                      {
                        El::BigFloat s = 0;
                        for(size_t k = 0; k < K; ++k)
                          s += xnew.CRef(ent * K + k, 0) * V2.CRef(a, k)
                               * V2.CRef(c, k);
                        const auto &xv = Xn.CRef(r * e + a, r * e + c);
                        emax = std::max(emax, El::Abs(s - xv));
                        xmax = std::max(xmax, El::Abs(xv));
                      }
                  if(emax != El::BigFloat(0))
                    worst_X_check = std::max(
                      worst_X_check, log10_abs(emax) - log10_abs(xmax));
                }
            }
        }
      t_carry += seconds_since(t);

      // write the block at --precision
      t = Clock::now();
      set_block_data_output_precision(precision);
      truncate(group.constraint_matrix, precision);
      truncate(group.constraint_constants, precision);
      for(auto &basis : group.bilinear_bases)
        truncate(basis, precision);
      {
        std::ofstream os(output / El::BuildString("block_info_", j, ".json"));
        write_block_info_json(os, group);
      }
      {
        const auto name = El::BuildString(
          "block_data_", j,
          out_format == Block_File_Format::json ? ".json" : ".bin");
        std::ofstream os(output / name, std::ios::binary);
        write_block_data(os, group, out_format);
        ASSERT(os.good(), "Error writing ", output / name);
      }
      t_write += seconds_since(t);
    }

  // Wait for the other ranks without spinning in MPI (their
  // threads can use this rank's core)
  {
    MPI_Request req;
    MPI_Ibarrier(MPI_COMM_WORLD, &req);
    int done = 0;
    while(true)
      {
        MPI_Test(&req, &done, MPI_STATUS_IGNORE);
        if(done)
          break;
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
      }
  }
  // y is unchanged; objective, normalization, control, pmp_info (rank 0)
  auto t = Clock::now();
  if(rank == 0 && !iterate_in.empty())
    {
      const auto y = read_text_matrix(iterate_in / "y.txt");
      ASSERT_EQUAL(y.Height(), static_cast<El::Int>(N));
      write_text_matrix(iterate_out / "y.txt", y);
      std::ofstream(iterate_out / "DONE") << "sdp_reencode\n";
    }
  if(rank == 0)
    {
      El::BigFloat c0 = objective_const;
      c0.SetPrecision(precision);
      truncate(b, precision);
      {
        std::ofstream os(output / "objectives.json");
        write_objectives_json(os, c0, b);
      }
      if(normalization.has_value())
        {
          std::ofstream os(output / "normalization.json");
          write_normalization_json(os, normalization.value());
        }
      {
        std::ofstream os(output / "control.json");
        write_control_json(os, num_blocks, args);
      }
      // pmp_info.json: the input's, with the new points and scalings
      {
        // re-read without kParseNumbersAsStringsFlag, so that integers
        // (dim, index) stay numbers; the high-precision numbers are strings
        rapidjson::Document out_info;
        {
          std::ifstream in(input / "pmp_info.json");
          rapidjson::IStreamWrapper wrapper(in);
          out_info.ParseStream(wrapper);
          ASSERT(!out_info.HasParseError() && out_info.IsArray()
                   && out_info.Size() == num_blocks,
                 "pmp_info.json");
        }
        auto &alloc = out_info.GetAllocator();
        for(size_t j = 0; j < num_blocks; ++j)
          {
            if(!new_points[j].has_value())
              continue;
            auto make = [&](const std::vector<El::BigFloat> &v) {
              rapidjson::Value arr(rapidjson::kArrayType);
              // at working precision: a carry from this SDP uses them
              for(const auto &e : v)
                arr.PushBack(rapidjson::Value(to_string(e).c_str(), alloc),
                             alloc);
              return arr;
            };
            out_info[j]["samplePoints"] = make(new_points[j]->points);
            out_info[j]["sampleScalings"] = make(new_points[j]->scalings);
            out_info[j]["reducedSampleScalings"]
              = make(new_points[j]->scalings);
          }
        std::ofstream os(output / "pmp_info.json");
        rapidjson::OStreamWrapper wrapper(os);
        rapidjson::Writer<rapidjson::OStreamWrapper> writer(wrapper);
        out_info.Accept(writer);
      }
    }
  t_write += seconds_since(t);

  // reports (maxima over ranks)
  using El::mpi::AllReduce;
  const auto comm = El::mpi::COMM_WORLD;
  digits_lost_points = AllReduce(digits_lost_points, El::mpi::MAX, comm);
  worst_basis_check = AllReduce(worst_basis_check, El::mpi::MAX, comm);
  worst_X_check = AllReduce(worst_X_check, El::mpi::MAX, comm);
  worst_basis_check_w = AllReduce(worst_basis_check_w, El::mpi::MAX, comm);
  worst_input_bases = AllReduce(worst_input_bases, El::mpi::MAX, comm);
  bases_not_polynomial = AllReduce(bases_not_polynomial, El::mpi::SUM, comm);
  const double times_local[4] = {t_read, t_points, t_carry, t_write};
  double times[4];
  for(int i = 0; i < 4; ++i)
    times[i] = AllReduce(times_local[i], El::mpi::MAX, comm);
  std::ofstream(output / "DONE") << "sdp_reencode\n";
  if(rank == 0)
    {
      std::cout.precision(6);
      const double extra = (working_precision - precision) * std::log10(2.0);
      std::cout << "sdp_reencode: " << num_blocks << " blocks, N = " << N
                << ", " << num_procs << " ranks, threads "
                << (threads_auto ? std::string("auto (rank 0: ")
                                     + std::to_string(g_threads) + ")"
                                 : std::to_string(g_threads))
                << ", working precision " << working_precision
                << " bits, written at " << precision
                << "\n  digits lost at the new points: " << digits_lost_points
                << " (the extra working precision has " << extra << ")\n";
      std::cout << "  written bases = sqrt(s) x polynomials to 1e"
                << worst_input_bases
                << " (projected onto them before use where within 1e-10)";
      if(bases_not_polynomial > 0)
        std::cout << "; WARNING: " << bases_not_polynomial
                  << " basis sets are not of that form (left as they are): "
                     "the carry of their blocks cannot be exact";
      std::cout << "\n";
      if(!iterate_in.empty())
        std::cout << "  checks: M q = q' at the new points to 1e"
                  << worst_basis_check
                  << " (relative; weighted by the new measure 1e"
                  << worst_basis_check_w << "); X' = sum u' A' to 1e"
                  << worst_X_check << " of X'\n";
      std::cout << "  seconds (max over ranks): read " << times[0]
                << ", points " << times[1] << ", iterate " << times[2]
                << ", write " << times[3] << "; wall "
                << seconds_since(t_start) << std::endl;
      if(digits_lost_points > 0 && digits_lost_points > extra - 9.6)
        std::cout << "  WARNING: the digits lost exceed the extra working "
                     "precision minus 32 bits: raise --workingPrecision"
                  << std::endl;
    }
}

int main(int argc, char **argv)
{
  Environment env(argc, argv);
  try
    {
      test_hooks::check_environment();
      sdp_reencode_run(std::vector<std::string>(argv, argv + argc));
    }
  catch(std::exception &e)
    {
      El::ReportException(e);
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  return 0;
}

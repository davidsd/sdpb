// pmp2sdp's assembled part (read_assemble), sampled directly at the sample points, against an
// independent evaluation of the part's polynomials.
//
// The test writes a small part: a 2x2 matrix, one chunk of three derivatives (0,0), (1,0), (2,0), and three keys (store files in
// Haskell `store` encoding, as blocks-3d writes them), shift 1/2 each:
//   key 0: one node ("const"), 4 of the prefactor's 6 poles: R_g has degree 2;
//   key 1: two nodes ("pair", weights 3/4, 1/4), all 6 poles; its numerators' top 3 coefficients are ~2^-430, below hyperion's
//          chop (sqrt(2^(1-832)) = 2^-415.5): the slot's chopped head;
//   key 2: two nodes, an operator M on the derivative index, 5 poles and one pole at y = 3/2 that the numerator cancels exactly
//          (hyperion's cancelRightmostPoleZeros).
// Key 0's numerator at derivative (2,0) is empty (no coefficients: an identically zero derivative); a pmp2sdp that read
// C.back() of it crashed.
// Entries: (0,0) = key 0 (zero at (2,0): an empty slot); (0,1) = 0.25 key 0 + 0.5 key 1 + 2 key 2; (1,1) = key 2.
// The reference builds each slot's polynomial P(x) = sum a b^(1/2)/(m! n!) [M] (sum_j w_j N_j)/(y - 3/2) at y = x + 1/2 times
// prod (x - q) over the rest of the prefactor's poles, by binomial sums at 2048 bits, chops it, and evaluates it by Horner at
// the part's sample points. read_assemble's values must agree to the working precision; the control (the head kept) must not.
// The second case builds the same part on groups of ranks, which split its work by derivative, and requires a single rank's bits.

#include "pmp_read/PMP_File_Parse_Result.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <gmpxx.h>
#include <unistd.h>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

std::string assemble_sha256_hex(const std::string &data);

namespace
{
  namespace fs = std::filesystem;
  constexpr mp_bitcnt_t ref_prec = 2048;
  using D = std::pair<long, long>;
  const std::vector<D> derivs = {{0, 0}, {1, 0}, {2, 0}};

  // a dyadic number m 2^e, as the store holds it
  struct Dyadic
  {
    mpz_class m;
    int64_t e;
    mpf_class value() const
    {
      mpf_class f(0, ref_prec);
      mpf_set_z(f.get_mpf_t(), m.get_mpz_t());
      if(e >= 0)
        mpf_mul_2exp(f.get_mpf_t(), f.get_mpf_t(), e);
      else
        mpf_div_2exp(f.get_mpf_t(), f.get_mpf_t(), -e);
      return f;
    }
  };
  using DPoly = std::vector<Dyadic>;

  void put_i64(std::string &out, int64_t v)
  {
    out.append(reinterpret_cast<const char *>(&v), 8);
  }
  void put_integer(std::string &out, const mpz_class &z)
  {
    if(z == 0)
      {
        out.push_back(0);
        put_i64(out, 0);
        return;
      }
    out.push_back(sgn(z) > 0 ? 1 : 2);
    mpz_class a = abs(z);
    size_t count = 0;
    std::vector<unsigned char> bytes((mpz_sizeinbase(a.get_mpz_t(), 2) + 7) / 8 + 1);
    mpz_export(bytes.data(), &count, -1, 1, 0, 0, a.get_mpz_t());
    put_i64(out, count);
    out.append(reinterpret_cast<const char *>(bytes.data()), count);
  }
  // DampedRational (Map (Int,Int) (Polynomial (Rounded ...))) (MultiSet Rational) after a 4-byte prefix
  void write_store(const fs::path &path, const std::map<D, DPoly> &numerators,
                   const std::vector<std::pair<mpq_class, int64_t>> &poles)
  {
    std::string out = "TEST";
    put_i64(out, numerators.size());
    for(auto &[d, poly] : numerators)
      {
        put_i64(out, d.first);
        put_i64(out, d.second);
        put_i64(out, poly.size());
        for(auto &c : poly)
          {
            put_integer(out, c.m);
            put_i64(out, c.e);
          }
      }
    put_i64(out, poles.size());
    for(auto &[q, occ] : poles)
      {
        put_integer(out, q.get_num());
        put_integer(out, q.get_den());
        put_i64(out, occ);
      }
    std::ofstream f(path, std::ios::binary);
    f << out;
  }

  // positive coefficients of size ~2^k, k in [lo, hi]
  DPoly random_poly(std::mt19937_64 &rng, size_t len, int lo, int hi)
  {
    DPoly p;
    std::uniform_int_distribution<int> k(lo, hi);
    for(size_t i = 0; i < len; ++i)
      {
        mpz_class m = mpz_class(rng() >> 1);
        m <<= 63;
        m += mpz_class(rng() >> 1);
        p.push_back({m, int64_t(k(rng)) - 126});
      }
    return p;
  }
  // (y - 3/2) q(y), exactly (dyadic)
  DPoly times_y_minus_3_2(const DPoly &q)
  {
    // all coefficients to the smallest exponent, minus 1 (for 3/2)
    int64_t e = 0;
    for(auto &c : q)
      e = std::min(e, c.e);
    e -= 1;
    std::vector<mpz_class> qi;
    for(auto &c : q)
      qi.push_back(c.m << (c.e - e)); // q_i = qi[i] 2^e
    DPoly out(q.size() + 1, Dyadic{0, e});
    for(size_t i = 0; i < q.size(); ++i)
      {
        out[i + 1].m += qi[i];
        out[i].m -= 3 * qi[i] / 2; // exact: qi[i] is even (e lowered by 1)
      }
    return out;
  }

  std::string str(const mpf_class &x)
  {
    mp_exp_t e;
    std::string digits = x.get_str(e, 10, 0);
    if(digits.empty())
      return "0";
    std::ostringstream os;
    bool neg = digits[0] == '-';
    if(neg)
      digits.erase(0, 1);
    os << (neg ? "-" : "") << "0." << digits << "e" << e;
    return os.str();
  }

  // The part's numerators and what the reference needs of them
  struct Test_Part
  {
    std::vector<std::vector<std::string>> rest;
    std::vector<std::vector<mpq_class>> weights;
    std::vector<std::vector<std::map<D, DPoly>>> N;
    std::map<D, std::vector<std::pair<D, std::string>>> M;
  };

  // writes the stores, the plan, the template and the binding (dir/T.bind3.json); the same files on every call
  Test_Part write_part(const fs::path &dir)
  {
    fs::remove_all(dir);
    fs::create_directories(dir / "R");
    std::mt19937_64 rng(1530);

    // the prefactor's poles Q and the reduced prefactor's (its 3 rightmost)
    const std::vector<std::string> Q = {"-3", "-2.5", "-2", "-1.5", "-1", "-0.5"};
    const mpq_class s(1, 2);
    // key poles in y (shifted back by s = 1/2): key 0 {-2.5, -1.5, -0.5, 0} (rest -2.5, -1.5); key 1 all of Q + 1/2;
    // key 2 Q + 1/2 without 0 (rest -0.5), and 3/2, cancelled
    auto q = [](long n, long d) { return mpq_class(n, d); };
    const std::vector<std::vector<std::pair<mpq_class, int64_t>>> key_poles = {
      {{q(-5, 2), 1}, {q(-3, 2), 1}, {q(-1, 2), 1}, {q(0, 1), 1}},
      {{q(-5, 2), 1}, {q(-2, 1), 1}, {q(-3, 2), 1}, {q(-1, 1), 1}, {q(-1, 2), 1}, {q(0, 1), 1}},
      {{q(-5, 2), 1}, {q(-2, 1), 1}, {q(-3, 2), 1}, {q(-1, 1), 1}, {q(-1, 2), 1}, {q(3, 2), 1}}};
    Test_Part t;
    t.rest = {{"-2.5", "-1.5"}, {}, {"-0.5"}};
    t.weights = {{q(1, 1)}, {q(3, 4), q(1, 4)}, {q(3, 4), q(1, 4)}};
    // numerators[key][node][d]
    auto &N = t.N;
    N.resize(3);
    for(size_t node = 0; node < 1; ++node)
      {
        std::map<D, DPoly> m;
        for(auto &d : derivs)
          m[d] = random_poly(rng, 8, -4, 4);
        m[{2, 0}].clear(); // An empty numerator
        N[0].push_back(m);
      }
    for(size_t node = 0; node < 2; ++node)
      {
        std::map<D, DPoly> m;
        for(auto &d : derivs)
          {
            DPoly p = random_poly(rng, 9, -4, 4);
            DPoly head = random_poly(rng, 3, -432, -428); // below the chop
            p.insert(p.end(), head.begin(), head.end());
            m[d] = p;
          }
        N[1].push_back(m);
      }
    for(size_t node = 0; node < 2; ++node)
      {
        std::map<D, DPoly> m;
        for(auto &d : derivs)
          m[d] = times_y_minus_3_2(random_poly(rng, 8, -4, 4));
        N[2].push_back(m);
      }
    std::vector<std::vector<std::string>> files(3);
    for(size_t key = 0; key < 3; ++key)
      for(size_t node = 0; node < N[key].size(); ++node)
        {
          const std::string f = "k" + std::to_string(key) + "n" + std::to_string(node) + ".store";
          write_store(dir / "R" / f, N[key][node], key_poles[key]);
          files[key].push_back(f);
        }
    // the operator M on key 2: (0,0) -> (0,0) + 0.25 (1,0); (1,0) -> 2 (1,0); (2,0) -> (2,0) + 0.5 (0,0)
    t.M = {
      {{0, 0}, {{{0, 0}, "1"}, {{1, 0}, "0.25"}}}, {{1, 0}, {{{1, 0}, "2"}}}, {{2, 0}, {{{2, 0}, "1"}, {{0, 0}, "0.5"}}}};

    // the plan, the template and the binding
    const std::string base = "0.5";
    auto json_list = [](const std::vector<std::string> &v) {
      std::string out = "[";
      for(size_t i = 0; i < v.size(); ++i)
        out += (i ? ",\"" : "\"") + v[i] + "\"";
      return out + "]";
    };
    const std::string prefactor = "{\"base\":\"" + base + "\",\"constant\":\"1\",\"poles\":" + json_list(Q) + "}";
    const std::string reduced
      = "{\"base\":\"" + base + "\",\"constant\":\"1\",\"poles\":" + json_list({"-1.5", "-1", "-0.5"}) + "}";
    std::ostringstream plan;
    plan << "{\"format\":\"pmp-part-plan\",\"version\":3,\"part\":{\"index\":0,\"name\":\"T1530\",\"kind\":\"continuum\"},"
         << "\"slots\":3,\"cost\":1,\"prefactor\":" << prefactor << ",\"reducedPrefactor\":" << reduced
         << ",\"groups\":{\"const\":1,\"pair\":2},\"derivative_sets\":[[[0,0],[1,0],[2,0]]],\"functions\":[";
    const std::vector<std::string> group = {"const", "pair", "pair"};
    for(size_t key = 0; key < 3; ++key)
      plan << (key ? "," : "") << "{\"id\":\"f" << key << "\",\"shift\":\"1/2\",\"group\":\"" << group[key]
           << "\",\"root\":\"R\",\"files\":" << json_list(files[key]) << (key == 2 ? ",\"operator\":\"M\"" : "") << "}";
    plan << "],\"chunks\":[{\"index\":0,\"slot0\":0,\"derivatives\":0,\"entries\":["
         << "{\"r\":0,\"c\":0,\"terms\":[[0,\"1.0\"]]},{\"r\":0,\"c\":1,\"terms\":[[0,\"0.25\"],[1,\"0.5\"],[2,\"2.0\"]]},"
         << "{\"r\":1,\"c\":1,\"terms\":[[2,\"1.0\"]]}]}]}";
    const std::string plan_text = plan.str();
    {
      std::ofstream f(dir / "T.plan3.json");
      f << plan_text;
    }
    {
      std::ofstream f(dir / "T.json");
      f << "{\"PositiveMatrixWithPrefactorArray\":[{\"prefactor\":" << prefactor << ",\"polynomials\":[";
      for(int r = 0; r < 2; ++r)
        {
          f << (r ? "," : "") << "[";
          for(int c = 0; c < 2; ++c)
            f << (c ? "," : "") << "[[\"0\"],[\"0\"],[\"0\"]]";
          f << "]";
        }
      f << "]}]}";
    }
    {
      std::ofstream f(dir / "T.bind3.json");
      f << "{\"format\":\"pmp-part-binding\",\"version\":3,\"plan\":\"" << (dir / "T.plan3.json").string()
        << "\",\"plan_sha256\":\"" << assemble_sha256_hex(plan_text) << "\",\"numeric\":\"" << (dir / "T.json").string()
        << "\",\"roots\":{\"R\":\"" << (dir / "R").string() << "\"},\"weights\":{\"const\":[\"1/1\"],\"pair\":[\"3/4\",\"1/4\"]},"
        << "\"precision\":832,\"operators\":{\"M\":{\"rows\":[";
      bool first = true;
      for(auto &[d, terms] : t.M)
        {
          f << (first ? "" : ",") << "{\"d\":[" << d.first << "," << d.second << "],\"terms\":[";
          for(size_t t = 0; t < terms.size(); ++t)
            f << (t ? "," : "") << "[[" << terms[t].first.first << "," << terms[t].first.second << "],\""
              << terms[t].second << "\"]";
          f << "]}";
          first = false;
        }
      f << "]}}}";
    }
    return t;
  }

  // m's values against the reference: an independent evaluation of the part's polynomials at m's sample points
  void check_against_reference(const Test_Part &t, const Polynomial_Vector_Matrix &m)
  {
    const auto &N = t.N;
    const auto &M = t.M;
    const auto &rest = t.rest;
    const auto &weights = t.weights;
    REQUIRE(m.is_sampled());
    const auto &values = m.sampled_values.value();
    const size_t npts = m.sample_points.size();
    // degree 9 (key 0: 8 coefficients + 2 rest poles - 1), so 9 + 1 + 3 - 6 points
    CHECK(npts == 7);

    // the reference at 2048 bits
    mpf_class b(2, ref_prec);
    mpf_sqrt(b.get_mpf_t(), b.get_mpf_t());
    b = 12 - 8 * b;
    mpf_class bs(0, ref_prec);
    mpf_sqrt(bs.get_mpf_t(), b.get_mpf_t()); // b^(1/2)
    const mpf_class half(0.5, ref_prec);
    auto to_f = [](const mpq_class &x) {
      mpf_class f(0, ref_prec);
      mpf_set_q(f.get_mpf_t(), x.get_mpq_t());
      return f;
    };
    auto term = [&](size_t key, const D &d) {
      // node sum (and operator), in y
      auto node_sum = [&](const D &din) {
        std::vector<mpf_class> c;
        for(size_t j = 0; j < N[key].size(); ++j)
          {
            const auto &p = N[key][j].at(din);
            if(c.size() < p.size())
              c.resize(p.size(), mpf_class(0, ref_prec));
            for(size_t i = 0; i < p.size(); ++i)
              c[i] += to_f(weights[key][j]) * p[i].value();
          }
        return c;
      };
      std::vector<mpf_class> c;
      if(key == 2)
        for(auto &[din, coef] : M.at(d))
          {
            const auto s_in = node_sum(din);
            if(c.size() < s_in.size())
              c.resize(s_in.size(), mpf_class(0, ref_prec));
            for(size_t i = 0; i < s_in.size(); ++i)
              c[i] += mpf_class(coef, ref_prec) * s_in[i];
          }
      else
        c = node_sum(d);
      if(key == 2)
        {
          // divide by (y - 3/2): the remainder is zero by construction
          std::vector<mpf_class> qt(c.size() - 1, mpf_class(0, ref_prec));
          mpf_class r(0, ref_prec);
          for(size_t i = c.size(); i-- > 0;)
            {
              r = r * mpf_class(1.5, ref_prec) + c[i];
              if(i > 0)
                qt[i - 1] = r;
            }
          CHECK(sgn(r) == 0);
          c = qt;
        }
      // scale, then shift y = x + 1/2 by binomial sums
      mpz_class fm, fn;
      mpz_fac_ui(fm.get_mpz_t(), d.first);
      mpz_fac_ui(fn.get_mpz_t(), d.second);
      const mpf_class scale = bs / mpf_class(mpz_class(fm * fn), ref_prec);
      const size_t L = c.size();
      std::vector<mpf_class> sh(L, mpf_class(0, ref_prec));
      for(size_t jj = 0; jj < L; ++jj)
        for(size_t ii = jj; ii < L; ++ii)
          {
            mpz_class binom;
            mpz_bin_uiui(binom.get_mpz_t(), ii, jj);
            mpf_class hp(1, ref_prec);
            for(size_t t = 0; t < ii - jj; ++t)
              hp *= half;
            sh[jj] += mpf_class(binom, ref_prec) * hp * c[ii] * scale;
          }
      // times prod (x - q) over the rest
      for(auto &qs : rest[key])
        {
          const mpf_class qq(qs, ref_prec);
          std::vector<mpf_class> out(sh.size() + 1, mpf_class(0, ref_prec));
          for(size_t i = 0; i < sh.size(); ++i)
            {
              out[i + 1] += sh[i];
              out[i] -= qq * sh[i];
            }
          sh = out;
        }
      return sh;
    };
    const std::vector<std::tuple<int, int, std::vector<std::pair<size_t, double>>>> entries
      = {{0, 0, {{0, 1.0}}}, {0, 1, {{0, 0.25}, {1, 0.5}, {2, 2.0}}}, {1, 1, {{2, 1.0}}}};
    mpf_class chop(1, ref_prec);
    mpf_div_2exp(chop.get_mpf_t(), chop.get_mpf_t(), 831);
    mpf_sqrt(chop.get_mpf_t(), chop.get_mpf_t());
    double worst = -1e9, head_effect = -1e9;
    size_t nchopped = 0, nzero = 0;
    for(auto &[r, c, terms] : entries)
      for(size_t k = 0; k < derivs.size(); ++k)
        {
          std::vector<mpf_class> P;
          for(auto &[key, a] : terms)
            {
              const auto t = term(key, derivs[k]);
              if(P.size() < t.size())
                P.resize(t.size(), mpf_class(0, ref_prec));
              for(size_t i = 0; i < t.size(); ++i)
                P[i] += mpf_class(a, ref_prec) * t[i];
            }
          const std::vector<mpf_class> full = P;
          while(!P.empty() && abs(P.back()) <= chop)
            P.pop_back();
          const auto &v = values(r, c).at(k);
          if(P.empty())
            {
              // An identically zero slot (key 0's empty numerator) is left empty, as today's route leaves P = 0
              ++nzero;
              CHECK(v.empty());
              CHECK(values(c, r).at(k).empty());
              continue;
            }
          if(P.size() < full.size())
            ++nchopped;
          auto horner = [](const std::vector<mpf_class> &p, const mpf_class &x) {
            mpf_class h(0, ref_prec);
            for(size_t i = p.size(); i-- > 0;)
              h = h * x + p[i];
            return h;
          };
          REQUIRE(v.size() == npts);
          CHECK(values(c, r).at(k) == v);
          for(size_t i = 0; i < npts; ++i)
            {
              const mpf_class x(m.sample_points[i].gmp_float, ref_prec);
              const mpf_class ref = horner(P, x), kept = horner(full, x);
              const mpf_class got(v[i].gmp_float, ref_prec);
              REQUIRE(sgn(ref) != 0);
              const double e = std::log2(mpf_class(abs(got - ref) / abs(ref)).get_d() + 1e-300);
              worst = std::max(worst, e);
              if(P.size() < full.size())
                head_effect = std::max(head_effect, std::log2(mpf_class(abs(kept - ref) / abs(ref)).get_d() + 1e-300));
            }
        }
    CAPTURE(worst, head_effect, nchopped, nzero);
    CHECK(nzero == 1);
    // the working precision is 768 + 64 bits; the values are rounded to 768
    CHECK(worst < -740);
    // the control: with the chopped head kept, the values would be off by far more than that
    CHECK(nchopped == 3);
    CHECK(head_effect > -700);
  }
}

TEST_CASE("read_assemble_direct")
{
  INFO("an assembled part sampled directly, against an independent evaluation");
  const fs::path dir = fs::temp_directory_path() / ("read_assemble_direct_" + std::to_string(::getpid()));
  const Test_Part t = write_part(dir);
  auto result = PMP_File_Parse_Result::read(dir / "T.bind3.json", -1, false, false, [](size_t) { return true; });
  REQUIRE(result.parsed_matrices.count(0) == 1);
  check_against_reference(t, result.parsed_matrices.at(0));
  fs::remove_all(dir);
}

// The part built by a group of ranks, which split its work by derivative (read_assemble's comm): the unit tests' ranks in
// groups of 2, 3 and 1 (ranks 0-1, 2-4, 5 and up), the matrix owned by the group's last rank. In a group of 3 each rank has one
// derivative, and the rank with (2,0) a lower degree than the others (key 0's numerator there is empty), so the group's ranks
// must agree on the degree. The owner's values must be the same bits as a single rank's, and pass the reference.
TEST_CASE("read_assemble_direct shared by ranks")
{
  INFO("an assembled part built by a group of ranks: the same values as on one rank");
  const El::mpi::Comm world = El::mpi::COMM_WORLD;
  const int rank = world.Rank();
  const int color = rank < 2 ? 0 : rank < 5 ? 1 : 2;
  El::mpi::Comm group;
  El::mpi::Split(world, color, rank, group);
  const int nranks = group.Size(), grank = group.Rank();
  const bool is_owner = grank == nranks - 1;
  CAPTURE(rank, color, nranks, grank);

  long id = ::getpid();
  MPI_Bcast(&id, 1, MPI_LONG, 0, world.comm);
  const fs::path dir
    = fs::temp_directory_path() / ("read_assemble_direct_group_" + std::to_string(id) + "_" + std::to_string(color));
  Test_Part t;
  if(grank == 0)
    t = write_part(dir);
  else if(is_owner)
    {
      // for the reference only: the files read are the first rank's
      const fs::path mine = dir.string() + "_r" + std::to_string(grank);
      t = write_part(mine);
      fs::remove_all(mine);
    }
  El::mpi::Barrier(group);

  // Every read before the checks, and an error kept for after them, so that a failure on one rank leaves no other rank of
  // its group waiting (the owner fails after the group's last collective)
  std::optional<PMP_File_Parse_Result> shared, single;
  std::string error;
  try
    {
      shared = PMP_File_Parse_Result::read(dir / "T.bind3.json", -1, false, false, [is_owner](size_t) { return is_owner; },
                                           group);
      if(is_owner)
        single = PMP_File_Parse_Result::read(dir / "T.bind3.json", -1, false, false, [](size_t) { return true; });
    }
  catch(std::exception &e)
    {
      error = e.what();
    }
  El::mpi::Barrier(group);
  if(grank == 0)
    fs::remove_all(dir);
  El::mpi::Free(group);

  INFO(error);
  REQUIRE(error.empty());
  if(!is_owner)
    {
      CHECK(shared->parsed_matrices.empty());
      return;
    }
  REQUIRE(shared->parsed_matrices.count(0) == 1);
  REQUIRE(single->parsed_matrices.count(0) == 1);
  const auto &m = shared->parsed_matrices.at(0), &m1 = single->parsed_matrices.at(0);
  REQUIRE(m.is_sampled());
  REQUIRE(m1.is_sampled());
  CHECK(m.sample_points == m1.sample_points);
  CHECK(m.sample_scalings == m1.sample_scalings);
  const auto &v = m.sampled_values.value(), &v1 = m1.sampled_values.value();
  REQUIRE(v.Height() == v1.Height());
  REQUIRE(v.Width() == v1.Width());
  for(size_t r = 0; r < v.Height(); ++r)
    for(size_t c = 0; c < v.Width(); ++c)
      CHECK(v(r, c) == v1(r, c));
  check_against_reference(t, m);
}

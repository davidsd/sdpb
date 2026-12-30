// pmp2sdp --encodingPoints: the rules for the encoding points, the step from
// the sample points to them, and the scale of the blocks of degree 0

#include "sdpb/matrix/resources.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"
#include "sdpb/pmp/encoding_points.hxx"
#include "sdpb/pmp/sampling.hxx"
#include "sdpb/pmp2sdp/Dual_Constraint_Group.hxx"
#include "sdpb/pmp2sdp/Dual_Constraint_Group/compute_initial_scale_log2.hxx"
#include "sdpb/pmp2sdp/Dual_Constraint_Group/sample_bilinear_basis.hxx"
#include "sdpb/pmp2sdp/Dual_Constraint_Group/scale_degree_0_blocks.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"

#include <catch2/catch_amalgamated.hpp>

#include "unit_tests/util/util.hxx"

#include <boost/math/constants/constants.hpp>

#include <limits>

namespace Sdpb
{
std::array<Polynomial_Vector, 2>
bilinear_basis(const std::vector<BigFloat> &sample_points,
               const std::vector<BigFloat> &sample_scalings);

namespace
{
Boost_Float rel_err(const Boost_Float &a, const Boost_Float &b)
{
  return Boost_Float(abs(a - b))
         / std::max(Boost_Float(abs(a)), Boost_Float(abs(b)));
}

// A deterministic "random" polynomial of the given degree
Polynomial test_polynomial(const size_t degree, const int seed)
{
  Polynomial p;
  p.coefficients.clear();
  for(size_t i = 0; i <= degree; ++i)
    {
      const int v = (37 * static_cast<int>(i) + 11 * seed + 5) % 23 - 11;
      p.coefficients.emplace_back(BigFloat(v == 0 ? 3 : v)
                                  / BigFloat(7 + seed + 2 * i));
    }
  return p;
}

// Newton divided differences: an independent evaluation of the
// interpolant of the values f at the points x, at y.
Boost_Float
newton_interpolant(const std::vector<Boost_Float> &x,
                   std::vector<Boost_Float> f, const Boost_Float &y)
{
  const size_t K = x.size();
  for(size_t j = 1; j < K; ++j)
    for(size_t i = K - 1; i >= j; --i)
      f[i] = (f[i] - f[i - 1]) / (x[i] - x[i - j]);
  Boost_Float r = f[K - 1];
  for(size_t i = K - 1; i-- > 0;)
    r = r * (y - x[i]) + f[i];
  return r;
}

Boost_Float eval(const Polynomial &p, const Boost_Float &x)
{
  Boost_Float r = 0;
  for(size_t i = p.coefficients.size(); i-- > 0;)
    r = r * x + to_Boost_Float(p.coefficients[i]);
  return r;
}

Polynomial_Vector_Matrix
make_pvm(const Simple_Matrix<Polynomial_Vector> &polys,
         const Damped_Rational &prefactor,
         const std::optional<Damped_Rational> &reduced = std::nullopt)
{
  return Polynomial_Vector_Matrix(polys, prefactor, reduced, std::nullopt,
                                  std::nullopt, std::nullopt, std::nullopt,
                                  std::nullopt);
}

// log2 of the largest |a - b| over entries (rows are orthonormal, so
// entries are O(1))
double log2_max_diff(const Simple_Matrix<BigFloat> &a,
                     const Simple_Matrix<BigFloat> &b)
{
  REQUIRE(a.Height() == b.Height());
  REQUIRE(a.Width() == b.Width());
  BigFloat m = 0;
  for(size_t i = 0; i < a.Height(); ++i)
    for(size_t j = 0; j < a.Width(); ++j)
      m = std::max(m, Abs(a(i, j) - b(i, j)));
  return m == BigFloat(0) ? -1e9
                          : static_cast<double>(log2(to_Boost_Float(m)));
}

// log2 of max |V V^T - 1|
double log2_orthonormality_error(const Simple_Matrix<BigFloat> &v)
{
  BigFloat m = 0;
  for(size_t i = 0; i < v.Height(); ++i)
    for(size_t j = 0; j < v.Height(); ++j)
      {
        BigFloat s = i == j ? -1 : 0;
        for(size_t k = 0; k < v.Width(); ++k)
          s += v(i, k) * v(j, k);
        m = std::max(m, Abs(s));
      }
  return m == BigFloat(0) ? -1e9
                          : static_cast<double>(log2(to_Boost_Float(m)));
}

// log2 of the largest |entry| of B and c, in Boost_Float (independent of
// the code's mpf_get_d_2exp)
Boost_Float log2_max_entry(const Dual_Constraint_Group &group)
{
  Boost_Float m = 0;
  for(const auto &c : group.constraint_constants)
    m = std::max(m, Boost_Float(abs(to_Boost_Float(c))));
  for(size_t j = 0; j < group.constraint_matrix.Width(); ++j)
    for(size_t i = 0; i < group.constraint_matrix.Height(); ++i)
      m = std::max(
        m, Boost_Float(abs(to_Boost_Float(group.constraint_matrix(i, j)))));
  REQUIRE(m > 0);
  return log2(m);
}

// p with every coefficient times 2^k (exact)
Polynomial_Vector times_power_of_2(Polynomial_Vector v, const int k)
{
  for(auto &p : v)
    for(auto &c : p.coefficients)
      for(int i = 0; i < std::abs(k); ++i)
        {
          if(k > 0)
            c *= 2;
          else
            c /= 2;
        }
  return v;
}

// A block encoded at its poleQuadrature points
Polynomial_Vector_Matrix
encoded_pvm(const Simple_Matrix<Polynomial_Vector> &polys,
            const Damped_Rational &prefactor)
{
  auto m = make_pvm(polys, prefactor);
  set_encoding_points(m, pole_quadrature_encoding_points(
                           m.reduced_prefactor, m.sample_points.size(),
                           encoding_points_scale(m.reduced_prefactor)));
  return m;
}

// a and b agree to within 2^-bits relative to max|a|, max|b| (entrywise)
bool same_entries(const Constraint_Matrix &a, const Constraint_Matrix &b,
                  const double bits)
{
  if(a.Height() != b.Height() || a.Width() != b.Width())
    return false;
  for(size_t i = 0; i < a.Height(); ++i)
    for(size_t j = 0; j < a.Width(); ++j)
      {
        const Boost_Float x = to_Boost_Float(a(i, j)),
                          y = to_Boost_Float(b(i, j));
        if(abs(x - y) > pow(Boost_Float(2), -bits)
                          * std::max(Boost_Float(abs(x)), Boost_Float(abs(y))))
          return false;
      }
  return true;
}

// Gives the blocks of degree 0 the scale of the others, as pmp2sdp does
Encoding_Scale scale_blocks(std::vector<Dual_Constraint_Group> &groups,
                            std::vector<Polynomial_Vector_Matrix> &matrices,
                            const mpi::Comm &comm)
{
  Block_Log2 encoded, degree_0;
  for(const auto &group : groups)
    add_block_log2(group, encoded, degree_0);
  const auto scale = gather_encoding_scale(encoded, degree_0, comm);
  for(const auto &[index, block_log2] : degree_0)
    for(size_t i = 0; i < groups.size(); ++i)
      if(groups[i].block_index == index)
        scale_degree_0_block(groups[i], matrices[i],
                             scale.degree_0_exponent(block_log2));
  return scale;
}

// The same zero segments and the same bits elsewhere
bool same_storage(const Constraint_Matrix &a, const Constraint_Matrix &b)
{
  if(a.Height() != b.Height() || a.Width() != b.Width()
     || a.values().size() != b.values().size())
    return false;
  for(size_t i = 0; i < a.Height(); ++i)
    for(size_t j = 0; j < a.Width(); ++j)
      if(a(i, j) != b(i, j))
        return false;
  return true;
}
}

TEST_CASE("encoding points")
{
  if(mpi::Rank() != 0)
    return;
  const double precision = gmp::Precision();
  const Boost_Float pi = boost::math::constants::pi<Boost_Float>();

  SECTION("bases by recurrence = Cholesky bases on the default points")
  {
    // exp(-x) with two poles, degree 12: the moments' Cholesky is accurate
    // here, so both constructions must give the same sampled bases.
    const Damped_Rational prefactor{
      1, Boost_Float(1) / boost::math::constants::e<Boost_Float>(), {-1, -2}};
    const size_t degree = 12;
    const auto boost_points = sample_points(degree + 1, prefactor);
    const auto points = to_BigFloat_Vector(boost_points);
    const auto scalings
      = to_BigFloat_Vector(sample_scalings(boost_points, prefactor));
    const auto basis = bilinear_basis(points, scalings);
    const auto cholesky = sample_bilinear_basis(basis, points, scalings);
    const auto recurrence = sample_orthonormal_basis(
      {basis[0].size(), basis[1].size()}, points, scalings);
    for(size_t parity : {0, 1})
      {
        CAPTURE(parity);
        REQUIRE(log2_max_diff(cholesky[parity], recurrence[parity])
                < -(precision - 64));
        REQUIRE(log2_orthonormality_error(recurrence[parity])
                < -(precision - 32));
      }
    // Control: moving one point changes the recurrence's bases
    auto moved = points;
    moved[3] *= BigFloat("1.000001");
    const auto recurrence_moved = sample_orthonormal_basis(
      {basis[0].size(), basis[1].size()}, moved, scalings);
    REQUIRE(log2_max_diff(cholesky[0], recurrence_moved[0]) > -40);
  }

  SECTION("pole quadrature without poles = Chebyshev points of x/(x+a)")
  {
    // g = (x + a)^(d+1): N_g = (2(d+1)/pi) atan sqrt(x/a), so the points
    // are a tan^2((2k-1) pi / (4(d+1))) and P_g = (d+1) sqrt(a) (x+a)^d / pi
    const Damped_Rational none{1, Boost_Float("0.2"), {}};
    const size_t num_points = 31;
    REQUIRE(encoding_points_scale(none) == BigFloat(10));
    const BigFloat a(5);
    const auto [points, scalings]
      = pole_quadrature_encoding_points(none, num_points, a);
    REQUIRE(points.size() == num_points);
    const Boost_Float a_bf = to_Boost_Float(a);
    for(size_t k = 0; k < num_points; ++k)
      {
        CAPTURE(k);
        const Boost_Float tangent = tan((2 * k + 1) * pi / (4 * num_points));
        const Boost_Float x = a_bf * tangent * tangent;
        REQUIRE(rel_err(to_Boost_Float(points[k]), x)
                < pow(Boost_Float(2), -(precision - 16)));
        const Boost_Float P_g
          = num_points * sqrt(a_bf) * pow(x + a_bf, int(num_points - 1)) / pi;
        REQUIRE(rel_err(to_Boost_Float(scalings[k]), 1 / P_g)
                < pow(Boost_Float(2), -(precision - 16)));
      }
  }

  SECTION("pole quadrature with poles: quadrature exact to degree d")
  {
    // d + 1 = 6 points, 5 poles, so g = prod (x + q_i) (x + a): with
    // c = {q_i, a} distinct, int_0^inf x^n dx / (sqrt(x) g(x))
    //   = pi sum_j (-c_j)^n / (sqrt(c_j) prod_{l != j} (c_l - c_j))
    // for n <= d (residues of z^(2n) / g(z^2) in the upper half-plane).
    const Damped_Rational poles{1,
                                Boost_Float("0.2"),
                                {Boost_Float("-0.3"), Boost_Float("-1.1"),
                                 Boost_Float("-2.7"), Boost_Float(-6),
                                 Boost_Float(-15)}};
    const size_t num_points = 6;
    REQUIRE(to_Boost_Float(encoding_points_scale(poles))
            == Boost_Float("2.7"));
    const BigFloat a = encoding_points_scale(poles) / 2;
    const auto [points, scalings]
      = pole_quadrature_encoding_points(poles, num_points, a);
    std::vector<Boost_Float> c{Boost_Float("0.3"), Boost_Float("1.1"),
                               Boost_Float("2.7"), Boost_Float(6),
                               Boost_Float(15),    to_Boost_Float(a)};
    for(size_t n = 0; n < num_points; ++n)
      {
        Boost_Float exact = 0;
        for(size_t j = 0; j < c.size(); ++j)
          {
            Boost_Float den = sqrt(c[j]);
            for(size_t l = 0; l < c.size(); ++l)
              if(l != j)
                den *= c[l] - c[j];
            exact += pow(-c[j], int(n)) / den;
          }
        exact *= pi;
        Boost_Float sum = 0;
        for(size_t k = 0; k < num_points; ++k)
          sum += to_Boost_Float(scalings[k])
                 * pow(to_Boost_Float(points[k]), int(n));
        CAPTURE(n);
        REQUIRE(rel_err(sum, exact) < pow(Boost_Float(2), -(precision - 24)));
      }
    // Control: a scaling perturbed by 1e-6 breaks the exactness
    {
      auto perturbed = scalings;
      perturbed[2] *= BigFloat("1.000001");
      const int n = num_points - 1;
      Boost_Float exact = 0, sum = 0;
      for(size_t j = 0; j < c.size(); ++j)
        {
          Boost_Float den = sqrt(c[j]);
          for(size_t l = 0; l < c.size(); ++l)
            if(l != j)
              den *= c[l] - c[j];
          exact += pow(-c[j], n) / den;
        }
      for(size_t k = 0; k < num_points; ++k)
        sum
          += to_Boost_Float(perturbed[k]) * pow(to_Boost_Float(points[k]), n);
      REQUIRE(rel_err(sum, pi * exact) > Boost_Float("1e-12"));
    }
  }

  SECTION("rows = w_j times the interpolant at y_j")
  {
    // A 2x2 block in the reduced format: prefactor poles {-1,-2,-3,-20,-30},
    // reduced {-1,-2,-3}; degree 9, so 8 sample points and the
    // program is the degree-7 interpolant of P / ((x+20)(x+30)).
    const Damped_Rational prefactor{
      1, Boost_Float("0.17"), {-1, -2, -3, -20, -30}};
    const Damped_Rational reduced{1, Boost_Float("0.17"), {-1, -2, -3}};
    const size_t degree = 9, vector_dim = 3;
    Simple_Matrix<Polynomial_Vector> polys(2, 2);
    for(int r = 0; r < 2; ++r)
      for(int s = 0; s < 2; ++s)
        {
          polys(r, s).clear();
          for(size_t n = 0; n < vector_dim; ++n)
            polys(r, s).push_back(
              test_polynomial(degree, 3 * std::min(r, s) + std::max(r, s)
                                        + 5 * static_cast<int>(n)));
        }
    auto m = make_pvm(polys, prefactor, reduced);
    const size_t K = m.sample_points.size();
    REQUIRE(K == 8);

    const Dual_Constraint_Group group_default(0, m);
    const auto [points, scalings] = pole_quadrature_encoding_points(
      m.reduced_prefactor, K, encoding_points_scale(m.reduced_prefactor));
    // the points reach far beyond the sample points
    REQUIRE(points.back() > 10 * m.sample_points.back());
    set_encoding_points(m, {points, scalings});
    const Dual_Constraint_Group group(0, m);
    REQUIRE(group.num_points == K);
    REQUIRE(group.constraint_matrix.Height() == 3 * K);
    REQUIRE(group.constraint_matrix.Width() == vector_dim - 1);
    CAPTURE(group.encoding_digits_lost);
    REQUIRE(group.encoding_digits_lost > 0);
    REQUIRE(group.encoding_digits_lost < precision * std::log10(2.0) / 2);

    // Reference: Newton form of the interpolant of R at the approximation
    // points, from the polynomials' coefficients.
    const auto ref_row
      = [&](const int r, const int s, const size_t n, const Boost_Float &y) {
          std::vector<Boost_Float> x, f;
          for(size_t k = 0; k < K; ++k)
            {
              const Boost_Float xk = to_Boost_Float(m.sample_points[k]);
              x.push_back(xk);
              f.push_back(eval(polys(r, s)[n], xk) / ((xk + 20) * (xk + 30)));
            }
          return newton_interpolant(x, f, y);
        };
    const Boost_Float tolerance
      = pow(Boost_Float(10), group.encoding_digits_lost)
        * pow(Boost_Float(2), -(precision - 24));
    const Boost_Float tolerance_default
      = pow(Boost_Float(2), -(precision - 24));
    size_t p = 0;
    for(int s = 0; s < 2; ++s)
      for(int r = 0; r <= s; ++r)
        for(size_t j = 0; j < K; ++j, ++p)
          {
            CAPTURE(r, s, j);
            const Boost_Float y = to_Boost_Float(points[j]);
            const Boost_Float w = to_Boost_Float(scalings[j]);
            Boost_Float row_max = 0;
            std::vector<Boost_Float> ref(vector_dim);
            for(size_t n = 0; n < vector_dim; ++n)
              {
                ref[n] = w * ref_row(r, s, n, y) * (n == 0 ? 1 : -1);
                row_max = std::max(row_max, Boost_Float(abs(ref[n])));
              }
            REQUIRE(abs(to_Boost_Float(group.constraint_constants[p]) - ref[0])
                    < tolerance * row_max);
            for(size_t n = 1; n < vector_dim; ++n)
              REQUIRE(
                abs(to_Boost_Float(group.constraint_matrix(p, n - 1)) - ref[n])
                < tolerance * row_max);
            // The default encoding's rows are r_k R(x_k)
            const Boost_Float x = to_Boost_Float(m.sample_points[j]);
            const Boost_Float rs
              = to_Boost_Float(m.reduced_sample_scalings[j]);
            const Boost_Float ref_default
              = rs * eval(polys(r, s)[0], x) / ((x + 20) * (x + 30));
            REQUIRE(
              rel_err(to_Boost_Float(group_default.constraint_constants[p]),
                      ref_default)
              < tolerance_default);
          }
    // Bases: recurrence at the encoding points, orthonormal rows
    const auto bases = sample_orthonormal_basis(
      {m.bilinear_basis[0].size(), m.bilinear_basis[1].size()}, points,
      scalings);
    for(size_t parity : {0, 1})
      {
        CAPTURE(parity);
        REQUIRE(group.bilinear_bases[parity].Height()
                == bases[parity].Height());
        REQUIRE(group.bilinear_bases[parity].Width() == K);
        for(size_t i = 0; i < bases[parity].Height(); ++i)
          for(size_t k = 0; k < K; ++k)
            REQUIRE(group.bilinear_bases[parity](i, k) == bases[parity](i, k));
        REQUIRE(log2_orthonormality_error(group.bilinear_bases[parity])
                < -(precision - 32));
      }

    // Control: a perturbed encoding point gives rows that fail the check
    {
      auto perturbed = points;
      perturbed[K - 1] *= BigFloat("1.000001");
      auto m2 = m;
      set_encoding_points(m2, {perturbed, scalings});
      const Dual_Constraint_Group group2(0, m2);
      const Boost_Float y = to_Boost_Float(points[K - 1]);
      const Boost_Float w = to_Boost_Float(scalings[K - 1]);
      const Boost_Float ref = w * ref_row(0, 0, 0, y);
      REQUIRE(abs(to_Boost_Float(group2.constraint_constants[K - 1]) - ref)
              > 1000 * tolerance * abs(ref));
    }
  }

  SECTION("a value far below the others of its column")
  {
    // P(x) = x at the points 1 and 2^e, written at the same points: the rows
    // are 1 and 2^e. At the usual precision of the products the 1 would be 0.
    const long exponent = std::lround(precision) + 128;
    Simple_Matrix<Polynomial_Vector> polys(1, 1);
    Polynomial x;
    x.coefficients = {BigFloat(0), BigFloat(1)};
    polys(0, 0) = {x, x};
    auto m = make_pvm(polys, Damped_Rational{1, Boost_Float("0.3"), {}});
    BigFloat large(1);
    large.gmp_float <<= exponent;
    m.sample_points = {BigFloat(1), large};
    m.sample_scalings = {BigFloat(1), BigFloat(1)};
    m.reduced_sample_scalings = m.sample_scalings;
    set_encoding_points(m, {m.sample_points, m.sample_scalings});
    const Dual_Constraint_Group group(0, m);
    // Up to rounding in the last bits, each relative to its own size
    const auto check = [&](const BigFloat &value, const BigFloat &expected) {
      CAPTURE(value, expected);
      REQUIRE(Abs(value - expected) <= BigFloat(
                Abs(expected).gmp_float >> (std::lround(precision) - 32)));
    };
    check(group.constraint_constants.at(0), BigFloat(1));
    check(group.constraint_constants.at(1), large);
    check(group.constraint_matrix(0, 0), BigFloat(-1));
    check(group.constraint_matrix(1, 0), -large);
    REQUIRE(group.encoding_digits_lost < 1);
  }

  SECTION("without a reduced prefactor the rows are w_j P(y_j)")
  {
    // The interpolant of a degree-d polynomial at d + 1 points is itself.
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4}};
    const size_t degree = 14;
    Simple_Matrix<Polynomial_Vector> polys(1, 1);
    polys(0, 0) = {test_polynomial(degree, 1), test_polynomial(degree, 2)};
    auto m = make_pvm(polys, prefactor);
    const size_t K = m.sample_points.size();
    REQUIRE(K == degree + 1);
    const auto [points, scalings] = pole_quadrature_encoding_points(
      m.reduced_prefactor, K, encoding_points_scale(m.reduced_prefactor) / 2);
    set_encoding_points(m, {points, scalings});
    const Dual_Constraint_Group group(0, m);
    const Boost_Float tolerance
      = pow(Boost_Float(10), group.encoding_digits_lost)
        * pow(Boost_Float(2), -(precision - 24));
    for(size_t j = 0; j < K; ++j)
      {
        CAPTURE(j);
        const Boost_Float y = to_Boost_Float(points[j]);
        const Boost_Float w = to_Boost_Float(scalings[j]);
        const Boost_Float c = w * eval(polys(0, 0)[0], y);
        const Boost_Float b = -w * eval(polys(0, 0)[1], y);
        const Boost_Float row_max
          = std::max(Boost_Float(abs(c)), Boost_Float(abs(b)));
        REQUIRE(abs(to_Boost_Float(group.constraint_constants[j]) - c)
                < tolerance * row_max);
        REQUIRE(abs(to_Boost_Float(group.constraint_matrix(j, 0)) - b)
                < tolerance * row_max);
      }
  }

  SECTION("the same bits for any number of threads")
  {
    // A 2x2 block of 1500 columns (several runs of columns a thread, and
    // more than one run on one thread), rows spread over many scales, every
    // seventh polynomial zero
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4}};
    Simple_Matrix<Polynomial_Vector> polys(2, 2);
    for(size_t r = 0; r < 2; ++r)
      for(size_t c = 0; c < 2; ++c)
        for(size_t n = 0; n < 1501; ++n)
          {
            auto p = times_power_of_2(
              {test_polynomial(6, 1 + (n + 3 * r + 3 * c) % 23)},
              int(n % 200) - 100);
            if(n % 7 == 3)
              for(auto &x : p[0].coefficients)
                x = 0;
            polys(r, c).push_back(p[0]);
          }
    const auto m = encoded_pvm(polys, prefactor);
    const Dual_Constraint_Group one = [&] {
      const Thread_Limit thread_limit(1);
      return Dual_Constraint_Group(0, m);
    }();
    REQUIRE(one.encoding_digits_lost > 0);
    REQUIRE(one.constraint_matrix.segment(0, 1) != nullptr);
    REQUIRE(one.constraint_matrix.segment(0, 2) == nullptr);
    for(const size_t num_threads : {2, 3, 16})
      {
        CAPTURE(num_threads);
        const Thread_Limit thread_limit(num_threads);
        const Dual_Constraint_Group other(0, m, nullptr, mpi::COMM_SELF,
                                          num_threads);
        REQUIRE(other.encoding_digits_lost == one.encoding_digits_lost);
        REQUIRE(other.constraint_constants == one.constraint_constants);
        REQUIRE(same_storage(other.constraint_matrix, one.constraint_matrix));
      }
  }

  SECTION("the normalization's chart formed when sampled: the same bits as "
          "the block converted first")
  {
    // The reference converts the whole block in place: p'_0 = p_max / n_max,
    // then for the other inputs in their order p'_i = p_i - n_i p'_0, with p_i
    // first made as long as p'_0. The inputs are shorter and longer than
    // p_max, and identically zero; two n_i are zero, so p'_5 = 0 - 0 p'_0 is
    // zero (its segment is not stored); p_7 nearly cancels n_7 p'_0.
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4}};
    const size_t max_index = 3, vector_dim = 9;
    std::vector<BigFloat> normalization;
    for(size_t i = 0; i < vector_dim; ++i)
      normalization.push_back(i == max_index ? BigFloat(-8)
                              : i == 5       ? BigFloat(0)
                                             : BigFloat(int(i) - 2) / 3);
    Simple_Matrix<Polynomial_Vector> polys(2, 2);
    for(size_t r = 0; r < 2; ++r)
      for(size_t c = 0; c < 2; ++c)
        for(size_t n = 0; n < vector_dim; ++n)
          {
            const size_t degree = n == max_index ? 12 : (3 * n + r + c) % 16;
            auto p = test_polynomial(degree, int(n + 5 * (r + c)));
            if(n == 5 || n == 6)
              p = Polynomial(); // zero, shorter than p_max
            polys(r, c).push_back(p);
          }
    // p_max = -8 q and p_7 = n_7 q
    for(size_t r = 0; r < 2; ++r)
      for(size_t c = 0; c < 2; ++c)
        {
          const Polynomial q = test_polynomial(12, int(r + c));
          polys(r, c).at(max_index).coefficients.clear();
          polys(r, c).at(7).coefficients.clear();
          for(const auto &x : q.coefficients)
            {
              polys(r, c).at(max_index).coefficients.push_back(x
                                                               * BigFloat(-8));
              polys(r, c).at(7).coefficients.push_back(normalization[7] * x);
            }
        }
    const auto converted = [&](const std::vector<BigFloat> &norm) {
      Simple_Matrix<Polynomial_Vector> out(2, 2);
      for(size_t r = 0; r < 2; ++r)
        for(size_t c = 0; c < 2; ++c)
          {
            auto v = polys(r, c);
            Polynomial constant = v.at(max_index) / norm.at(max_index);
            v.erase(v.begin() + max_index);
            v.insert(v.begin(), std::move(constant));
            const auto &p0 = v.at(0).coefficients;
            size_t output_index = 1;
            for(size_t i = 0; i < norm.size(); ++i)
              {
                if(i == max_index)
                  continue;
                auto &coeffs = v.at(output_index++).coefficients;
                coeffs.resize(std::max(coeffs.size(), p0.size()));
                for(size_t d = 0; d < p0.size(); ++d)
                  coeffs.at(d) -= norm.at(i) * p0.at(d);
              }
            out(r, c) = v;
          }
      return out;
    };
    const auto same
      = [](const Dual_Constraint_Group &a, const Dual_Constraint_Group &b) {
          return a.constraint_constants == b.constraint_constants
                 && same_storage(a.constraint_matrix, b.constraint_matrix);
        };
    // n_7 moved by one part in 2^(precision / 2): the values see it
    auto moved = normalization;
    BigFloat tiny = 1;
    for(int i = 0; i < precision / 2; ++i)
      tiny /= 2;
    moved[7] *= BigFloat(1) + tiny;
    const auto ref_polys = converted(normalization),
               control_polys = converted(moved);
    REQUIRE(ref_polys(0, 0).at(5).coefficients.size() == 13);
    for(const auto &x : ref_polys(0, 0).at(5).coefficients)
      REQUIRE(x == BigFloat(0));
    for(const bool encoded : {false, true})
      {
        CAPTURE(encoded);
        const auto block = [&](const Simple_Matrix<Polynomial_Vector> &p) {
          return encoded ? encoded_pvm(p, prefactor) : make_pvm(p, prefactor);
        };
        // The same sample points for all three
        const auto input = block(polys);
        auto reference = input, control = input;
        reference.polynomials = ref_polys;
        control.polynomials = control_polys;
        const Dual_Constraint_Group formed(0, input, &normalization);
        REQUIRE(same(formed, Dual_Constraint_Group(0, reference)));
        REQUIRE(formed.constraint_matrix.segment(0, 4) == nullptr);
        REQUIRE_FALSE(same(formed, Dual_Constraint_Group(0, control)));
      }
  }

  SECTION("degree 1 (two points)")
  {
    // The smallest block that has encoding points.  Without a reduced
    // prefactor (P of degree 1) the rows are w_j P(y_j); with one (P of
    // degree 2, one pole removed), w_j times the line through
    // R = P / (x + 4) at the two sample points.
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4}};
    const Damped_Rational reduced{1, Boost_Float("0.3"), {-0.5}};
    for(const bool with_reduced : {false, true})
      {
        CAPTURE(with_reduced);
        Simple_Matrix<Polynomial_Vector> polys(1, 1);
        // with the reduced prefactor one pole is removed, so P has degree
        // 2 and R degree 1
        const size_t degree = with_reduced ? 2 : 1;
        polys(0, 0) = {test_polynomial(degree, 1), test_polynomial(degree, 2)};
        auto m = with_reduced ? make_pvm(polys, prefactor, reduced)
                              : make_pvm(polys, prefactor);
        const size_t K = m.sample_points.size();
        REQUIRE(K == 2);
        const auto [points, scalings] = pole_quadrature_encoding_points(
          m.reduced_prefactor, K, encoding_points_scale(m.reduced_prefactor));
        REQUIRE(points.size() == K);
        set_encoding_points(m, {points, scalings});
        const Dual_Constraint_Group group(0, m);
        REQUIRE(group.num_points == K);
        const Boost_Float tolerance
          = pow(Boost_Float(10), group.encoding_digits_lost)
            * pow(Boost_Float(2), -(precision - 24));
        // R at the sample points, and its line at y
        const auto R = [&](const size_t n, const Boost_Float &x) {
          Boost_Float r = eval(polys(0, 0)[n], x);
          if(with_reduced)
            r /= x + 4;
          return r;
        };
        const Boost_Float x0 = to_Boost_Float(m.sample_points[0]),
                          x1 = to_Boost_Float(m.sample_points[1]);
        for(size_t j = 0; j < K; ++j)
          {
            CAPTURE(j);
            const Boost_Float y = to_Boost_Float(points[j]);
            const Boost_Float w = to_Boost_Float(scalings[j]);
            const auto line = [&](const size_t n) {
              return R(n, x0) + (R(n, x1) - R(n, x0)) * (y - x0) / (x1 - x0);
            };
            const Boost_Float c = w * line(0), b = -w * line(1);
            const Boost_Float row_max
              = std::max(Boost_Float(abs(c)), Boost_Float(abs(b)));
            REQUIRE(abs(to_Boost_Float(group.constraint_constants[j]) - c)
                    < tolerance * row_max);
            REQUIRE(abs(to_Boost_Float(group.constraint_matrix(j, 0)) - b)
                    < tolerance * row_max);
          }
        for(size_t parity : {0, 1})
          {
            CAPTURE(parity);
            REQUIRE(group.bilinear_bases[parity].Width() == K);
            REQUIRE(group.bilinear_bases[parity].Height() == 1);
            REQUIRE(log2_orthonormality_error(group.bilinear_bases[parity])
                    < -(precision - 32));
          }
      }
  }

  SECTION("degree 0 (one point)")
  {
    // A constant block: one point, an even basis of one element and an empty
    // odd basis.  (pmp2sdp leaves such blocks at their sample points; the
    // step must still handle them.)  Moving its point to y with
    // scaling w gives the row w R(x_0): R is constant.
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {}};
    Simple_Matrix<Polynomial_Vector> polys(1, 1);
    polys(0, 0) = {test_polynomial(0, 1), test_polynomial(0, 2)};
    auto m = make_pvm(polys, prefactor);
    REQUIRE(m.sample_points.size() == 1);
    const Dual_Constraint_Group group_default(0, m);
    const BigFloat y("2.5"), w("0.75");
    set_encoding_points(m, {{y}, {w}});
    const Dual_Constraint_Group group(0, m);
    REQUIRE(group.num_points == 1);
    REQUIRE(group.encoding_digits_lost < 1e-10);
    const BigFloat sigma = m.reduced_sample_scalings[0];
    REQUIRE(rel_err(to_Boost_Float(group.constraint_constants[0]),
                    to_Boost_Float(w * group_default.constraint_constants[0]
                                   / sigma))
            < pow(Boost_Float(2), -(precision - 8)));
    REQUIRE(rel_err(to_Boost_Float(group.constraint_matrix(0, 0)),
                    to_Boost_Float(w * group_default.constraint_matrix(0, 0)
                                   / sigma))
            < pow(Boost_Float(2), -(precision - 8)));
    REQUIRE(group.bilinear_bases[0].Height() == 1);
    REQUIRE(group.bilinear_bases[0].Width() == 1);
    REQUIRE(rel_err(to_Boost_Float(group.bilinear_bases[0](0, 0)), 1)
            < pow(Boost_Float(2), -(precision - 8)));
    REQUIRE(group.bilinear_bases[1].Height() == 0);
    REQUIRE(group.bilinear_bases[1].Height()
            == group_default.bilinear_bases[1].Height());
  }

  SECTION("degree-0 blocks: brought to the other blocks' median scale")
  {
    // Three encoded blocks whose rows differ by 2^60 and 2^-90 (the
    // median is the middle one's), a 1x1 constant block far above them
    // (2^300), a 2x2 constant block far below (2^-250, with a prefactor, so
    // its point is not 0), and a constant block that is zero.  Each
    // degree-0 block is multiplied by the power of 2 that brings its largest
    // |entry| to the median; nothing else changes.
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4}};
    const Damped_Rational none{1, 1, {}};
    const Damped_Rational shifted{1, Boost_Float("0.3"), {-2}};
    std::vector<Polynomial_Vector_Matrix> matrices;
    for(const int k : {60, 0, -90})
      {
        Simple_Matrix<Polynomial_Vector> polys(1, 1);
        polys(0, 0)
          = times_power_of_2({test_polynomial(6, 1), test_polynomial(6, 2),
                              test_polynomial(5, 3)},
                             k);
        matrices.push_back(encoded_pvm(polys, prefactor));
      }
    {
      Simple_Matrix<Polynomial_Vector> polys(1, 1);
      polys(0, 0) = times_power_of_2(
        {test_polynomial(0, 4), test_polynomial(0, 5), test_polynomial(0, 6)},
        300);
      matrices.push_back(make_pvm(polys, none));
    }
    {
      Simple_Matrix<Polynomial_Vector> polys(2, 2);
      for(int r = 0; r < 2; ++r)
        for(int c = 0; c < 2; ++c)
          polys(r, c) = times_power_of_2(
            {test_polynomial(0, 7 + r + c), test_polynomial(0, 9 + r * c),
             test_polynomial(0, 11 + std::min(r, c) + 2 * std::max(r, c))},
            -250);
      matrices.push_back(make_pvm(polys, shifted));
    }
    {
      Simple_Matrix<Polynomial_Vector> polys(1, 1);
      Polynomial zero;
      zero.coefficients = {BigFloat(0)};
      polys(0, 0) = {zero, zero, zero};
      matrices.push_back(make_pvm(polys, none));
    }
    std::vector<Dual_Constraint_Group> groups;
    for(size_t i = 0; i < matrices.size(); ++i)
      groups.emplace_back(i, matrices[i]);
    const auto groups_before = groups;
    const auto matrices_before = matrices;

    std::vector<Boost_Float> encoded_log2;
    for(size_t i = 0; i < 3; ++i)
      encoded_log2.push_back(log2_max_entry(groups[i]));
    std::sort(encoded_log2.begin(), encoded_log2.end());
    const Boost_Float median = encoded_log2[1];

    const auto scale = scale_blocks(groups, matrices, mpi::COMM_SELF);
    // The zero block has no logarithm
    REQUIRE(scale.encoded.size() == 3);
    REQUIRE(scale.degree_0.size() == 2);
    REQUIRE(abs(Boost_Float(scale.median_log2()) - median) < 1e-9);

    for(size_t i = 0; i < groups.size(); ++i)
      {
        CAPTURE(i);
        const auto &g = groups[i], &g0 = groups_before[i];
        for(int parity = 0; parity < 2; ++parity)
          REQUIRE(
            log2_max_diff(g.bilinear_bases[parity], g0.bilinear_bases[parity])
            == -1e9);
        if(i < 3 || i == 5)
          {
            // encoded blocks and the zero block: unchanged
            REQUIRE(same_storage(g.constraint_matrix, g0.constraint_matrix));
            REQUIRE(g.constraint_constants == g0.constraint_constants);
            REQUIRE(matrices[i].sample_scalings
                    == matrices_before[i].sample_scalings);
            REQUIRE(matrices[i].reduced_sample_scalings
                    == matrices_before[i].reduced_sample_scalings);
            continue;
          }
        // the exponent, from the independent median; a degree-0 block's
        // scale is its largest |entry| over b^2, b its bilinear basis
        REQUIRE(g0.bilinear_bases[0].Height() == 1);
        REQUIRE(g0.bilinear_bases[0].Width() == 1);
        const Boost_Float log2_b2
          = 2 * log2(abs(to_Boost_Float(g0.bilinear_bases[0](0, 0))));
        if(i == 4)
          REQUIRE(abs(log2_b2) > 0.5); // sigma != 1 (a prefactor with a pole)
        const Boost_Float before = log2_max_entry(g0) - log2_b2;
        const long e = static_cast<long>(round(median - before));
        CAPTURE(e);
        REQUIRE(std::abs(e) > 200);
        REQUIRE(abs(log2_max_entry(g) - log2_b2 - median) <= 0.5 + 1e-9);
        // every entry of B and c, and the scalings, times 2^e
        BigFloat factor = 1;
        for(long k = 0; k < std::abs(e); ++k)
          {
            if(e > 0)
              factor *= 2;
            else
              factor /= 2;
          }
        Constraint_Matrix expected(g0.constraint_matrix);
        for(auto &x : expected.values())
          x *= factor;
        REQUIRE(same_entries(g.constraint_matrix, expected, precision - 2));
        REQUIRE(g.constraint_constants.size()
                == g0.constraint_constants.size());
        for(size_t p = 0; p < g.constraint_constants.size(); ++p)
          REQUIRE(rel_err(to_Boost_Float(g.constraint_constants[p]),
                          to_Boost_Float(g0.constraint_constants[p] * factor))
                  < pow(Boost_Float(2), -(precision - 2)));
        REQUIRE(rel_err(to_Boost_Float(matrices[i].sample_scalings.at(0)),
                        to_Boost_Float(matrices_before[i].sample_scalings.at(0)
                                       * factor))
                < pow(Boost_Float(2), -(precision - 2)));
        REQUIRE(
          rel_err(to_Boost_Float(matrices[i].reduced_sample_scalings.at(0)),
                  to_Boost_Float(
                    matrices_before[i].reduced_sample_scalings.at(0) * factor))
          < pow(Boost_Float(2), -(precision - 2)));
        // The same block given these sample scalings in the input has the
        // same rows, but its bilinear basis is sqrt(2^e) times larger: A
        // would scale with B and c, and the block's term in Q would not
        // change.  The scaling keeps the basis (and so A).
        const Polynomial_Vector_Matrix m_input(
          matrices[i].polynomials, matrices[i].prefactor, std::nullopt,
          std::nullopt, matrices_before[i].sample_points,
          matrices[i].sample_scalings, matrices[i].reduced_sample_scalings,
          std::nullopt);
        const Dual_Constraint_Group g_input(i, m_input);
        REQUIRE(same_entries(g.constraint_matrix, g_input.constraint_matrix,
                             precision - 2));
        for(size_t p = 0; p < g.constraint_constants.size(); ++p)
          REQUIRE(rel_err(to_Boost_Float(g.constraint_constants[p]),
                          to_Boost_Float(g_input.constraint_constants[p]))
                  < pow(Boost_Float(2), -(precision - 2)));
        REQUIRE(abs(log2(to_Boost_Float(g_input.bilinear_bases[0](0, 0))
                         / to_Boost_Float(g.bilinear_bases[0](0, 0)))
                    - Boost_Float(e) / 2)
                < 1e-30);
      }

    // Without encoded blocks nothing is scaled
    std::vector<Polynomial_Vector_Matrix> only_constant{matrices_before[3]};
    std::vector<Dual_Constraint_Group> only_constant_groups;
    only_constant_groups.emplace_back(0, only_constant[0]);
    const auto none_scale
      = scale_blocks(only_constant_groups, only_constant, mpi::COMM_SELF);
    REQUIRE(none_scale.encoded.empty());
    REQUIRE(none_scale.degree_0.size() == 1);
    REQUIRE(only_constant_groups[0].constraint_constants
            == groups_before[3].constraint_constants);
  }

  SECTION("median")
  {
    REQUIRE(median({3.0}) == 3.0);
    REQUIRE(median({5.0, -1.0, 2.0}) == 2.0);
    REQUIRE(median({5.0, -1.0, 2.0, 10.0}) == 3.5);
    REQUIRE_THROWS(median({}));
  }

  SECTION("encoding points = sample points reproduce the default")
  {
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4, -9}};
    const Damped_Rational reduced{1, Boost_Float("0.3"), {-0.5}};
    Simple_Matrix<Polynomial_Vector> polys(1, 1);
    polys(0, 0) = {test_polynomial(12, 3), test_polynomial(12, 4)};
    auto m = make_pvm(polys, prefactor, reduced);
    const Dual_Constraint_Group group_default(0, m);
    set_encoding_points(m, {m.sample_points, m.reduced_sample_scalings});
    const Dual_Constraint_Group group(0, m);
    REQUIRE(group.encoding_digits_lost == 0);
    for(size_t j = 0; j < m.sample_points.size(); ++j)
      {
        CAPTURE(j);
        REQUIRE(rel_err(to_Boost_Float(group.constraint_constants[j]),
                        to_Boost_Float(group_default.constraint_constants[j]))
                < pow(Boost_Float(2), -(precision - 8)));
        REQUIRE(rel_err(to_Boost_Float(group.constraint_matrix(j, 0)),
                        to_Boost_Float(group_default.constraint_matrix(j, 0)))
                < pow(Boost_Float(2), -(precision - 8)));
      }
  }

  SECTION("set_encoding_points rejects bad input")
  {
    const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5}};
    Simple_Matrix<Polynomial_Vector> polys(1, 1);
    polys(0, 0) = {test_polynomial(4, 1), test_polynomial(4, 2)};
    auto m = make_pvm(polys, prefactor);
    std::vector<BigFloat> pts{1, 2, 3, 4, 5}, sc{1, 1, 1, 1, 1};
    REQUIRE_THROWS(set_encoding_points(m, {{1, 2, 3, 4}, {1, 1, 1, 1}}));
    REQUIRE_THROWS(set_encoding_points(m, {{1, 2, 2, 4, 5}, sc}));
    REQUIRE_THROWS(set_encoding_points(m, {pts, {1, 1, 0, 1, 1}}));
    REQUIRE_THROWS(set_encoding_points(m, {{-1, 2, 3, 4, 5}, sc}));
    REQUIRE_NOTHROW(set_encoding_points(m, {pts, sc}));
  }
}

TEST_CASE("encoding points: largest eigenvalue of a constant block")
{
  Dual_Constraint_Group group;
  group.dim = 2;
  group.num_points = 1;
  group.bilinear_bases[0] = Simple_Matrix<BigFloat>(1, 1);
  group.bilinear_bases[0](0, 0) = 1;
  auto &B = group.constraint_matrix;
  B = Constraint_Matrix(1, 3, 2, [](size_t, size_t) { return true; });
  CHECK(degree_0_term_log2(group) == -std::numeric_limits<double>::infinity());

  // B has one nonzero column (1, 0, -1). B B^T kills the all-ones vector.
  *B.segment(0, 0) = 1;
  *B.segment(2, 0) = -1;
  CHECK(std::abs(degree_0_term_log2(group) - 1) < 1e-12);

  // Its two columns are now orthogonal with squared norms 18 and 16.
  // The largest diagonal entry of B B^T sees only the smaller one.
  *B.segment(0, 0) = 3;
  *B.segment(2, 0) = -3;
  *B.segment(1, 1) = 4;
  CHECK(std::abs(degree_0_term_log2(group) - std::log2(18.0)) < 1e-12);
}

TEST_CASE("encoding points: the scale of degree-0 blocks over all ranks")
{
  // Every rank holds one encoded block, its rows times 2^(40 rank); rank 0
  // also holds a constant block.  The median is over all ranks' blocks.
  const int rank = mpi::Rank(), num_procs = mpi::Size();
  const Damped_Rational prefactor{1, Boost_Float("0.3"), {-0.5, -4}};
  std::vector<Polynomial_Vector_Matrix> matrices;
  {
    Simple_Matrix<Polynomial_Vector> polys(1, 1);
    polys(0, 0) = times_power_of_2(
      {test_polynomial(5, 1), test_polynomial(5, 2)}, 40 * rank);
    matrices.push_back(encoded_pvm(polys, prefactor));
  }
  if(rank == 0)
    {
      Simple_Matrix<Polynomial_Vector> polys(1, 1);
      polys(0, 0) = {test_polynomial(0, 4), test_polynomial(0, 5)};
      matrices.push_back(make_pvm(polys, Damped_Rational{1, 1, {}}));
    }
  std::vector<Dual_Constraint_Group> groups;
  for(size_t i = 0; i < matrices.size(); ++i)
    groups.emplace_back(num_procs * i + rank, matrices[i]);
  // log2 max of rank 0's block: the others are +40 r exactly (powers of 2)
  const Boost_Float base = log2_max_entry(groups[0]) - 40 * rank;
  std::vector<Boost_Float> all;
  for(int r = 0; r < num_procs; ++r)
    all.push_back(base + 40 * r);
  const Boost_Float median
    = num_procs % 2 == 1 ? all[num_procs / 2]
                         : (all[num_procs / 2 - 1] + all[num_procs / 2]) / 2;
  // its basis is 1 (sigma = 1: no poles, base 1)
  const Boost_Float constant_before
    = rank == 0 ? log2_max_entry(groups[1]) : Boost_Float(0);

  const auto scale = scale_blocks(groups, matrices, mpi::COMM_WORLD);
  CAPTURE(rank, num_procs, scale.median_log2());
  REQUIRE(scale.degree_0.size() == 1);
  REQUIRE(scale.encoded.size() == static_cast<size_t>(num_procs));
  REQUIRE(abs(Boost_Float(scale.median_log2()) - median) < 1e-6);
  if(rank == 0)
    {
      REQUIRE(scale.degree_0_exponent(scale.degree_0.front().second)
              == static_cast<int64_t>(round(median - constant_before)));
      REQUIRE(abs(log2_max_entry(groups[1]) - median) <= 0.5 + 1e-6);
    }
}
}

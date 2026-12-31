#include "sdpb/pmp_read/pmp_read.hxx"

#include "sdpb/sdpb_util/Simple_Matrix.hxx"

namespace Sdpb
{
namespace
{
Polynomial_Vector
compute_orthogonal_polynomials(const std::vector<BigFloat> &bilinear_table)
{
  SDPB_ASSERT_EQUAL(bilinear_table.size() % 2, 1,
               SDPB_DEBUG_STRING(bilinear_table.size()));

  // M(i,j) is the inner product of the monomials of degrees i and j.
  // These small matrices can need all the guard digits of the conversion,
  // including precisions above the solver's compiled range.
  const size_t size = bilinear_table.size() / 2 + 1;
  Simple_Matrix<BigFloat> U(size, size);
  for(size_t j = 0; j < size; ++j)
    for(size_t i = 0; i <= j; ++i)
      U(i, j) = bilinear_table[i + j];

  // M = U^T U. Keep the order of the rank-one updates and the single
  // reciprocal per row so that the polynomial coefficients keep their bits.
  for(size_t k = 0; k < size; ++k)
    {
      SDPB_ASSERT(U(k, k).Sign() > 0, "Nonpositive moment matrix pivot ", k);
      U(k, k) = Sqrt(U(k, k));
      const auto inverse = 1 / U(k, k);
      for(size_t j = k + 1; j < size; ++j)
        {
          U(k, j) *= inverse;
          for(size_t i = k + 1; i <= j; ++i)
            U(i, j) -= U(k, i) * U(k, j);
        }
    }

  BigFloat minimum = U(0, 0), maximum = minimum;
  for(size_t i = 1; i < size; ++i)
    {
      minimum = std::min(minimum, U(i, i));
      maximum = std::max(maximum, U(i, i));
    }
  // Estimate the conditioning from the spread of the Cholesky pivots.
  const auto condition_number = maximum * maximum / minimum / minimum;
  BigFloat threshold = 1;
  threshold.gmp_float <<= gmp::Precision() / 2;
  if(condition_number > threshold)
    SDPB_PRINT_WARNING("bilinear bases: moment matrix is ill-conditioned, "
                       "this may reduce SDPB accuracy: ",
                       SDPB_DEBUG_STRING(condition_number));

  // The coefficients of polynomial j are column j of U^-1.
  Polynomial_Vector result(size);
  for(size_t j = 0; j < size; ++j)
    {
      auto &x = result[j].coefficients;
      x.resize(j + 1, 0);
      x[j] = 1;
      for(size_t k = j + 1; k-- > 0;)
        {
          x[k] /= U(k, k);
          for(size_t i = 0; i < k; ++i)
            x[i] -= U(i, k) * x[k];
        }
    }
  return result;
}
}

std::array<Polynomial_Vector, 2>
bilinear_basis(const std::vector<BigFloat> &sample_points,
               const std::vector<BigFloat> &sample_scalings)
{
  const size_t degree = sample_points.size() - 1;
  if(degree == 0)
    {
      Polynomial_Vector basis_0, basis_1;
      basis_0.push_back(Polynomial(1, 1));
      return {basis_0, basis_1};
    }

  std::vector<BigFloat> bilinear_table_all(degree + 1, 0);

  for(size_t i = 0; i < sample_points.size(); ++i)
    {
      BigFloat x_pow_n = 1;
      for(size_t n = 0; n < bilinear_table_all.size(); ++n)
        {
          bilinear_table_all.at(n) += x_pow_n * sample_scalings.at(i);
          x_pow_n *= sample_points.at(i);
        }
    }

  std::array<std::vector<BigFloat>, 2> bilinear_tables;
  const size_t delta1 = degree / 2;
  const size_t delta2 = (degree + 1) / 2 - 1;

  bilinear_tables[0] = std::vector(
    bilinear_table_all.begin(), bilinear_table_all.begin() + 2 * delta1 + 1);

  bilinear_tables[1]
    = std::vector(bilinear_table_all.begin() + 1,
                  bilinear_table_all.begin() + 1 + 2 * delta2 + 1);

  return {compute_orthogonal_polynomials(bilinear_tables[0]),
          compute_orthogonal_polynomials(bilinear_tables[1])};
}
}

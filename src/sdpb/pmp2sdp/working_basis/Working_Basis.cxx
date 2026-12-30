#include "Working_Basis.hxx"

#include "sdpb/sdpb_util/Working_Basis_Header.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <fstream>
#include <string>

namespace Sdpb
{
namespace
{
// x rounded to significant_bits, as MpE
std::string to_string(const BigFloat &x, const long significant_bits)
{
  long exponent = 0;
  mpf_get_d_2exp(&exponent, x.gmp_float.get_mpf_t());
  BigFloat scaled(x);
  multiply_by_power_of_2(scaled.gmp_float, significant_bits - exponent);
  scaled += BigFloat(scaled.Sign() > 0 ? 0.5 : -0.5);
  mpz_class mantissa;
  mpz_set_f(mantissa.get_mpz_t(), scaled.gmp_float.get_mpf_t());
  return mantissa.get_str() + "p"
         + std::to_string(exponent - significant_bits);
}
}

size_t Working_Basis::num_entries() const
{
  size_t result = 0;
  for(const auto &column : columns)
    result += column.size();
  return result;
}

void write_working_basis(const std::filesystem::path &path,
                         const Working_Basis &basis,
                         const long significant_bits)
{
  std::ofstream output(path);
  output << Working_Basis_Header{basis.columns.size(),
                                 basis.expected_digits_lost};
  for(size_t j = 0; j < basis.columns.size(); ++j)
    {
      const auto &column = basis.columns[j];
      output << j << " " << column.size();
      for(const auto &[i, t] : column)
        output << " " << i << " " << to_string(t, significant_bits);
      output << "\n";
    }
  SDPB_ASSERT(output.good(), "Error when writing ", path);
}

Working_Basis read_working_basis(const std::filesystem::path &path)
{
  std::ifstream input(path);
  SDPB_ASSERT(input.good(), "Cannot open ", path);
  const auto header = read_working_basis_header(input, path.string());
  const size_t size = header.num_columns;
  Working_Basis result;
  result.expected_digits_lost = header.expected_digits_lost;
  result.columns.resize(size);
  std::vector<size_t> last_column(size, size);
  for(size_t k = 0; k < size; ++k)
    read_basis_column(
      input, k, last_column, [&](const size_t row, const std::string &text) {
        const auto [mantissa, exponent] = split_basis_entry(text);
        BigFloat value(mantissa);
        multiply_by_power_of_2(value.gmp_float, exponent);
        result.columns[k].emplace_back(row, std::move(value));
      });
  require_end_of_basis(input);
  return result;
}
}

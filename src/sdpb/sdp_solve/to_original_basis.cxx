#include "to_original_basis.hxx"
#include "z_normalization.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/sdpb_util/Working_Basis_Header.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <fstream>

namespace Sdpb
{
namespace
{
struct Text_Entry
{
  size_t column;
  std::string value;
};

SDP_Working_Basis::Entry parse_entry(const Text_Entry &entry)
{
  const auto [mantissa, exponent] = split_basis_entry(entry.value);
  mpz_class integer;
  SDPB_ASSERT(integer.set_str(mantissa, 10) == 0,
              "Invalid mantissa in basis entry");
  return {entry.column, std::move(integer), exponent};
}

// Visit disjoint rows in parallel, in batches bounded by twice the number
// of columns. The entries of each row arrive in column order.
template <class Visit>
void visit_rows(std::istream &basis, const size_t size, const Visit &visit)
{
  const auto header = read_working_basis_header(basis, "the working basis");
  SDPB_ASSERT_EQUAL(header.num_columns, size);
  std::vector<size_t> last_column(size, size);
  size_t column = 0;
  while(column < size)
    {
      std::vector<std::vector<Text_Entry>> rows(size);
      size_t buffered = 0;
      while(buffered < size && column < size)
        {
          buffered += read_basis_column(
            basis, column, last_column,
            [&](const size_t row, std::string value) {
              rows[row].push_back({column, std::move(value)});
            });
          ++column;
        }
      parallel_for(size, [&](const size_t row) {
        if(!rows[row].empty())
          visit(row, rows[row]);
      });
    }
  require_end_of_basis(basis);
}

template <class Visit>
void visit_rows(const SDP_Working_Basis::Rows &rows, const size_t size,
                const Visit &visit)
{
  SDPB_ASSERT_EQUAL(rows.size(), size);
  parallel_for(size, [&](const size_t row) { visit(row, rows[row]); });
}

const SDP_Working_Basis::Entry &
parse_entry(const SDP_Working_Basis::Entry &entry)
{
  return entry;
}

template <class Basis>
std::vector<Boost_Float>
multiply_basis(Basis &basis, const std::vector<std::string> &y,
               const SDP_Normalization &working, const mp_bitcnt_t bits)
{
  // The normalized component can contain a unit correction to a very
  // large number. Keep that correction when terms in T z cancel.
  const auto z
    = z_normalization::z_entries(y, working.values, working.eliminated, bits);
  const auto working_bits = z_normalization::working_precision(
    z, working.values, working.eliminated, bits);
  Scoped_Boost_Float_Precision precision(working_bits);
  std::vector<Boost_Float> weights;
  weights.reserve(z.size());
  for(const auto &entry : z)
    weights.emplace_back(entry);

  // Each worker owns its result row. Even if the worker has a different
  // default, round the entry and then the product at the sum's precision.
  std::vector<Boost_Float> result(z.size());
  visit_rows(basis, z.size(), [&](const size_t row, const auto &entries) {
    auto &sum = result[row].backend().data();
    Boost_Float term;
    auto &value = term.backend().data();
    mpfr_set_prec(value, mpfr_get_prec(sum));
    for(const auto &source : entries)
      {
        const auto &entry = parse_entry(source);
        mpfr_set_z(value, entry.mantissa.get_mpz_t(), MPFR_RNDN);
        mpfr_mul_2si(value, value, entry.exponent, MPFR_RNDN);
        mpfr_mul(value, value, weights.at(entry.column).backend().data(),
                 MPFR_RNDN);
        mpfr_add(sum, sum, value, MPFR_RNDN);
      }
  });
  return result;
}
}

SDP_Working_Basis::Rows read_basis_rows(std::istream &basis, const size_t size)
{
  SDP_Working_Basis::Rows rows(size);
  visit_rows(basis, size, [&](const size_t row, const auto &entries) {
    for(const auto &entry : entries)
      rows[row].push_back(parse_entry(entry));
  });
  return rows;
}

std::vector<Boost_Float>
apply_working_basis(std::istream &basis, const std::vector<std::string> &y,
                    const SDP_Normalization &working, const mp_bitcnt_t bits)
{
  return multiply_basis(basis, y, working, bits);
}

std::vector<Boost_Float>
apply_working_basis(const SDP_Working_Basis::Rows &rows,
                    const std::vector<std::string> &y,
                    const SDP_Normalization &working, const mp_bitcnt_t bits)
{
  return multiply_basis(rows, y, working, bits);
}

Original_Functional
to_original_basis(const SDP_Working_Basis &working_basis, const Matrix &y,
                  const SDP_Normalization &normalization)
{
  const auto &original = working_basis.original_normalization;
  SDPB_ASSERT_EQUAL(original.values.size(), normalization.values.size());
  const auto bits = std::max<mp_bitcnt_t>(working_basis.precision,
                                          GMP_NUMB_BITS * y.num_words());

  // Restore the eliminated component before multiplying by T. The
  // original normalization may eliminate a different component.
  const auto entries = z_normalization::printed_entries(y);
  const auto functional = [&] {
    if(working_basis.cached_matrix)
      return apply_working_basis(*working_basis.cached_matrix, entries,
                                 normalization, bits);
    auto matrix = working_basis.open_matrix();
    return apply_working_basis(matrix, entries, normalization, bits);
  }();
  std::vector<std::string> result;
  for(size_t i = 0; i < functional.size(); ++i)
    if(i != original.eliminated)
      result.push_back(functional[i].str(0, std::ios_base::fmtflags()));
  return {std::move(result), original, bits};
}
}

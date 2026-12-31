#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "write_block_data.hxx"

#include "write_vector.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/boost_serialization.hxx"

#include <cmath>
#include <string>

namespace Sdpb
{
namespace
{
// Numbers of the conversion truncated to the precision of the file.
// The result of an operator() is valid until the next one.
class Truncate
{
public:
  explicit Truncate(const mp_bitcnt_t precision) : number(0, precision) {}

  [[nodiscard]] mp_bitcnt_t precision() const { return number.Precision(); }

  const BigFloat &operator()(const BigFloat &x)
  {
    mpf_set(number.gmp_float.get_mpf_t(), x.gmp_float.get_mpf_t());
    return number;
  }
  std::vector<BigFloat> operator()(const std::vector<BigFloat> &values)
  {
    std::vector<BigFloat> result;
    result.reserve(values.size());
    for(const auto &x : values)
      result.emplace_back((*this)(x), precision());
    return result;
  }

private:
  BigFloat number;
};

// B and the bilinear bases are given to an archive as this one class, because
// an archive describes each class where it first occurs
class Archived_Matrix
{
public:
  Archived_Matrix(const Constraint_Matrix &matrix, Truncate &truncate)
      : constraint_matrix(&matrix), truncate(truncate)
  {}
  Archived_Matrix(const Simple_Matrix<BigFloat> &matrix, Truncate &truncate)
      : dense(&matrix), truncate(truncate)
  {}

  template <class Archive> void serialize(Archive &ar, unsigned)
  {
    if(dense != nullptr)
      save(ar, dense->Height(), dense->Width(),
           [this](const int row, const int column) -> const BigFloat & {
             return dense->operator()(row, column);
           });
    else
      save(ar, constraint_matrix->Height(), constraint_matrix->Width(),
           [this](const int row, const int column) -> const BigFloat & {
             return (*constraint_matrix)(row, column);
           });
  }

private:
  // One of the two
  const Constraint_Matrix *constraint_matrix = nullptr;
  const Simple_Matrix<BigFloat> *dense = nullptr;
  Truncate &truncate;

  template <class Archive, class Entry>
  void save(Archive &ar, const int height, const int width, const Entry &entry)
  {
    archive::save_matrix(
      ar, height, width,
      [&](const int row, const int column) -> const BigFloat & {
        return truncate(entry(row, column));
      });
  }
};

void write_block_data_bin(std::ostream &output_stream,
                          const Dual_Constraint_Group &group,
                          Truncate &truncate)
{
  boost::archive::binary_oarchive ar(output_stream);
  // The reader needs the precision to read the numbers
  const mp_bitcnt_t precision = truncate.precision();
  ar << precision;
  // write fields in the same order as in Dual_Constraint_Group declaration
  // TODO use the same order in JSON?
  const Archived_Matrix B(group.constraint_matrix, truncate),
    even_basis(group.bilinear_bases[0], truncate),
    odd_basis(group.bilinear_bases[1], truncate);
  const auto c = truncate(group.constraint_constants);
  ar << B;
  ar << c;
  ar << even_basis;
  ar << odd_basis;
}

template <class Matrix_Entry>
void write_matrix(std::ostream &output_stream, const int height,
                  const int width, const Matrix_Entry &entry,
                  const std::string &indentation)
{
  output_stream << indentation << "[\n";
  for(int row = 0; row < height; ++row)
    {
      if(row != 0)
        {
          output_stream << ",\n";
        }
      output_stream << indentation << "  [\n";
      for(int column = 0; column < width; ++column)
        {
          if(column != 0)
            {
              output_stream << ",\n";
            }
          output_stream << indentation << "    \"" << entry(row, column)
                        << "\"";
        }
      output_stream << "\n" << indentation << "  ]";
    }
  output_stream << "\n" << indentation << "]";
}

void write_block_data_json(std::ostream &output_stream,
                           const Dual_Constraint_Group &group,
                           Truncate &truncate)
{
  // As set_stream_precision(), at the precision of the file
  output_stream.precision(std::ceil(truncate.precision() * std::log10(2.0))
                          + 1);

  const auto write_basis = [&](const Simple_Matrix<BigFloat> &basis) {
    // Ensure that each bilinearBasis is sampled the correct number
    // of times
    SDPB_ASSERT_EQUAL(basis.Width(), group.num_points);
    write_matrix(
      output_stream, basis.Height(), basis.Width(),
      [&](const int row, const int column) -> const BigFloat & {
        return truncate(basis(row, column));
      },
      "  ");
  };
  const auto &B = group.constraint_matrix;
  SDPB_ASSERT_EQUAL(B.Height(), group.constraint_constants.size());

  output_stream << "{\n  \"bilinear_bases_even\":\n";
  write_basis(group.bilinear_bases[0]);
  output_stream << ",\n  \"bilinear_bases_odd\":\n";
  write_basis(group.bilinear_bases[1]);
  output_stream << ",\n  \"c\":\n";
  write_vector(output_stream, truncate(group.constraint_constants), "  ");
  output_stream << ",\n  \"B\":\n";
  write_matrix(
    output_stream, B.Height(), B.Width(),
    [&](const int row, const int column) -> const BigFloat & {
      return truncate(B(row, column));
    },
    "  ");
  output_stream << "\n}\n";
}
}

void write_block_data(std::ostream &output_stream,
                      const Dual_Constraint_Group &group,
                      const Block_File_Format format,
                      const mp_bitcnt_t precision)
{
  Truncate truncate(precision);
  switch(format)
    {
    case Block_File_Format::bin:
      write_block_data_bin(output_stream, group, truncate);
      break;
    case Block_File_Format::json:
      write_block_data_json(output_stream, group, truncate);
      break;
    default: SDPB_RUNTIME_ERROR("Unknown Block_File_Format: ", format);
    }
}
}

#include "Dual_Constraint_Group.hxx"
#include "write_vector.hxx"
#include "sdpb_util/ostream/set_stream_precision.hxx"

#include <cmath>
#include "Block_File_Format.hxx"
#include "sdpb_util/assert.hxx"

#include <boost/serialization/vector.hpp>
#include <boost/archive/binary_oarchive.hpp>

#include <iostream>

namespace
{
  template <class Matrix>
  void write_matrix(std::ostream &output_stream, const Matrix &matrix,
                    const std::string &indentation)
  {
    output_stream << indentation << "[\n";
    for(int row = 0; row < matrix.Height(); ++row)
      {
        if(row != 0)
          {
            output_stream << ",\n";
          }
        output_stream << indentation << "  [\n";
        for(int column = 0; column < matrix.Width(); ++column)
          {
            if(column != 0)
              {
                output_stream << ",\n";
              }
            output_stream << indentation << "    \"" << matrix(row, column)
                          << "\"";
          }
        output_stream << "\n" << indentation << "  ]";
      }
    output_stream << "\n" << indentation << "]";
  }

  // Serialize B and both bases through the same matrix type. Boost
  // emits matrix class metadata once per archive. The segmented case
  // emits the same dimensions and column-major sequence of BigFloats
  // as boost_serialization.hxx, including its one-byte zero flags.
  struct Matrix_Output
  {
    const El::Matrix<El::BigFloat> &dense;
    const Sampled_Segments *segments = nullptr;

    El::Int Width() const { return segments ? segments->width : dense.Width(); }
    El::Int Height() const
    { return segments ? segments->pairs * segments->length : dense.Height(); }

    const El::BigFloat &operator()(size_t row, size_t col) const
    {
      if(!segments)
        return dense.CRef(row, col);
      const size_t at = segments->offset(row / segments->length, col);
      static const El::BigFloat zero(0);
      return at == Sampled_Segments::absent
               ? zero : segments->values[at + row % segments->length];
    }

    template <class Archive>
    void serialize(Archive &ar, const unsigned version)
    {
      if(!segments)
        {
          boost::serialization::save(ar, dense, boost::serialization::version_type(version));
          return;
        }
      const El::Int ld = std::max<El::Int>(1, Height());
      ar & Height();
      ar & Width();
      ar & ld;
      for(El::Int col = 0; col < Width(); ++col)
        for(El::Int row = 0; row < ld; ++row)
          ar & (*this)(row, col);
    }
  };

  void write_bilinear_bases(std::ostream &output_stream,
                            const Dual_Constraint_Group &group)
  {
    output_stream << "  \"bilinear_bases_even\":\n";
    for(auto basis(group.bilinear_bases.begin());
        basis != group.bilinear_bases.end(); ++basis)
      {
        if(basis != group.bilinear_bases.begin())
          {
            output_stream << ",\n  \"bilinear_bases_odd\":\n";
          }
        // Ensure that each bilinearBasis is sampled the correct number
        // of times
        ASSERT_EQUAL(basis->Width(), group.num_points);
        write_matrix(output_stream, *basis, "  ");
      }
    output_stream << ",\n";
  }

  void write_primal_objective_c(std::ostream &output_stream,
                                const Dual_Constraint_Group &group)
  {
    if(!group.segments)
      ASSERT_EQUAL(group.constraint_matrix.Height(),
                   group.constraint_constants.size());

    output_stream << "  \"c\":\n";
    write_vector(output_stream, group.constraint_constants, "  ");
    output_stream << ",\n";
  }

  void write_free_var_matrix(std::ostream &output_stream,
                             const Dual_Constraint_Group &group)
  {
    output_stream << "  \"B\":\n";
    write_matrix(output_stream, Matrix_Output{group.constraint_matrix,
      group.segments ? &*group.segments : nullptr}, "  ");
    output_stream << "\n";
  }

  // pmp2sdp --encodingPoints computes at a higher precision than it writes
  // (set_block_data_output_precision); 0: the working precision.
  mp_bitcnt_t block_data_output_precision = 0;
  mp_bitcnt_t output_precision()
  {
    return block_data_output_precision != 0 ? block_data_output_precision
                                            : El::gmp::Precision();
  }

  void write_block_data_json(std::ostream &output_stream,
                             const Dual_Constraint_Group &group)
  {
    set_stream_precision(output_stream);
    if(block_data_output_precision != 0)
      output_stream.precision(
        std::ceil(block_data_output_precision * std::log10(2.0)) + 1);
    output_stream << "{\n";
    write_bilinear_bases(output_stream, group);
    write_primal_objective_c(output_stream, group);
    write_free_var_matrix(output_stream, group);
    output_stream << "}\n";
  }

  void write_block_data_bin(std::ostream &output_stream,
                            const Dual_Constraint_Group &group)
  {
    boost::archive::binary_oarchive ar(output_stream);
    // store precision in order to ensure correct deserialization
    // (the numbers themselves must have been truncated to this precision,
    // see set_block_data_output_precision)
    ar << output_precision();
    // write fields in the same order as in Dual_Constraint_Group declaration
    // TODO use the same order in JSON?
    ar << Matrix_Output{group.constraint_matrix,
                        group.segments ? &*group.segments : nullptr};
    ar << group.constraint_constants;
    ASSERT_EQUAL(group.bilinear_bases.size(), 2);
    ar << Matrix_Output{group.bilinear_bases[0]};
    ar << Matrix_Output{group.bilinear_bases[1]};
  }
}

void set_block_data_output_precision(const mp_bitcnt_t precision)
{
  // GMP rounds a precision up to whole limbs (224 -> 256): the block files
  // carry the rounded value, as El::gmp::Precision() would report it.
  block_data_output_precision = 0;
  if(precision != 0)
    {
      mpf_t rounded;
      mpf_init2(rounded, precision);
      block_data_output_precision = mpf_get_prec(rounded);
      mpf_clear(rounded);
    }
  // Binary blocks: El's layout with the output precision's limb count
  // (sdpb_util/boost_serialization.hxx)
  sdpb_serialization::output_num_limbs()
    = block_data_output_precision == 0
          || block_data_output_precision == El::gmp::Precision()
        ? 0
        : sdpb_serialization::num_limbs_for_precision(
          block_data_output_precision);
}

void write_block_data(std::ostream &os, const Dual_Constraint_Group &group,
                      Block_File_Format format)
{
  switch(format)
    {
    case Block_File_Format::bin: write_block_data_bin(os, group); break;
    case Block_File_Format::json: write_block_data_json(os, group); break;
    default: RUNTIME_ERROR("Unknown Block_File_Format: ", format);
    }
}
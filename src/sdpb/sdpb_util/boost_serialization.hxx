#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/serialization.hpp>
#include <boost/serialization/split_free.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/serialization/version.hpp>

#include <algorithm>
#include <climits>
#include <type_traits>

namespace Sdpb
{
// The block header gives the width on disk. Keep it local to the
// archive, so parallel readers never change the process precision.
struct Archive_Precision
{
  mp_bitcnt_t bits = gmp::Precision();
};
template <class Archive>
void set_archive_precision(Archive &ar, mp_bitcnt_t bits)
{
  SDPB_ASSERT(bits != 0 && bits % GMP_NUMB_BITS == 0,
              "Invalid GMP precision in binary SDP: ", bits);
  ar.template get_helper<Archive_Precision>().bits = bits;
}
namespace archive
{
// Version 1 omits the body for an exact zero. A nonzero number is
// stored in the native GMP format of the writer at the file precision.
template <class Archive, class Number>
void scalar(Archive &ar, Number &value, unsigned version)
{
  if(version > 0)
    {
      bool zero = false;
      if constexpr(Archive::is_saving::value)
        zero = value == Number(0);
      ar & zero;
      if(zero)
        {
          if constexpr(Archive::is_loading::value)
            value = 0;
          return;
        }
    }
  std::vector<byte> buffer(value.SerializedSize());
  if constexpr(Archive::is_saving::value)
    value.Serialize(buffer.data());
  ar &boost::serialization::make_array(buffer.data(), buffer.size());
  if constexpr(Archive::is_loading::value)
    value.Deserialize(buffer.data());
}

// The existing block format uses three native int dimensions,
// including the leading dimension of the column-major buffer.
template <class Archive, class Matrix>
void save_matrix(Archive &ar, const Matrix &matrix)
{
  SDPB_ASSERT(matrix.Height() <= INT_MAX && matrix.Width() <= INT_MAX
                && matrix.LDim() <= INT_MAX,
              "Matrix exceeds binary SDP dimensions");
  const int height = matrix.Height(), width = matrix.Width(),
            stride = matrix.LDim();
  ar & height & width & stride;
  ar &boost::serialization::make_array(matrix.LockedBuffer(),
                                       size_t(stride) * width);
}
// The same format for a matrix that is not stored as one: entry(row, column)
// returns a number, or a reference to one.
template <class Archive, class Entry>
void save_matrix(Archive &ar, const int height, const int width,
                 const Entry &entry)
{
  using Number = std::decay_t<decltype(entry(0, 0))>;
  // A stored matrix without rows still has a leading dimension of 1
  const int stride = std::max(1, height);
  ar & height & width & stride;
  if(height == 0)
    {
      const Number zero(0);
      for(int column = 0; column < width; ++column)
        ar & zero;
      return;
    }
  for(int column = 0; column < width; ++column)
    for(int row = 0; row < height; ++row)
      {
        const Number &value = entry(row, column);
        ar & value;
      }
}
template <class Archive, class Matrix>
void load_matrix(Archive &ar, Matrix &matrix)
{
  int height, width, stride;
  ar & height & width & stride;
  SDPB_ASSERT(height >= 0 && width >= 0 && stride >= height,
              "Invalid matrix dimensions in binary SDP");
  matrix.Resize(height, width, stride);
  ar &boost::serialization::make_array(matrix.Buffer(),
                                       size_t(stride) * width);
}
}
}
namespace boost::serialization
{
template <class Archive>
void serialize(Archive &ar, Sdpb::BigFloat &value, unsigned version)
{
  if constexpr(Archive::is_loading::value)
    {
      const auto bits = ar.template get_helper<Sdpb::Archive_Precision>().bits;
      if(value.Precision() != bits)
        value.gmp_float.set_prec(bits);
    }
  Sdpb::archive::scalar(ar, value, version);
}
template <class Archive>
void serialize(Archive &ar, Sdpb::Simple_Matrix<Sdpb::BigFloat> &matrix,
               unsigned)
{
  if constexpr(Archive::is_loading::value)
    Sdpb::archive::load_matrix(ar, matrix);
  else
    Sdpb::archive::save_matrix(ar, matrix);
}
}
BOOST_CLASS_VERSION(Sdpb::BigFloat, 1)
BOOST_CLASS_TRACKING(Sdpb::BigFloat, boost::serialization::track_never)
BOOST_CLASS_TRACKING(Sdpb::Simple_Matrix<Sdpb::BigFloat>,
                     boost::serialization::track_never)

#pragma once

#include "sdpb/sdpb_util/boost_serialization.hxx"
#include <El.hpp>

namespace boost::serialization
{
template <class Archive>
void serialize(Archive &ar, El::BigFloat &value, unsigned version)
{
  Sdpb::binary_archive::scalar(ar, value, version);
}

template <class Archive, class Ring>
void serialize(Archive &ar, El::Matrix<Ring> &matrix, unsigned)
{
  if constexpr(Archive::is_loading::value)
    Sdpb::binary_archive::load_matrix(ar, matrix);
  else
    Sdpb::binary_archive::save_matrix(ar, matrix);
}
}
BOOST_CLASS_VERSION(El::BigFloat, 1)
BOOST_CLASS_TRACKING(El::BigFloat, boost::serialization::track_never)
BOOST_CLASS_TRACKING(El::Matrix<El::BigFloat>,
                     boost::serialization::track_never)

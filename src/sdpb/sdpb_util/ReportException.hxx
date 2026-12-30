#pragma once

#include "BuildString.hxx"
#include "mpi.hxx"

#include <exception>
#include <iostream>

namespace Sdpb
{
// As El::ReportException()
inline void ReportException(const std::exception &e)
{
  // One string, so that the lines of several processes don't mix
  std::cerr << BuildString("Process ", mpi::Rank(),
                           " caught error message: ", e.what(), "\n")
            << std::flush;
}
}

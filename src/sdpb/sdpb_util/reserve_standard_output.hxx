#pragma once

#include <boost/iostreams/device/file_descriptor.hpp>
#include <boost/iostreams/stream.hpp>

#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <unistd.h>

namespace Sdpb
{
using Reply_Stream
  = boost::iostreams::stream<boost::iostreams::file_descriptor_sink>;

// Call once per process before MPI starts. Only this stream writes to the
// caller. Even a library writing directly to descriptor 1 goes to the log.
// An executed child must not keep the caller's pipe open.
[[nodiscard]] inline Reply_Stream reserve_standard_output()
{
  const int output = fcntl(STDOUT_FILENO, F_DUPFD_CLOEXEC, STDERR_FILENO + 1);
  if(output < 0 || dup2(STDERR_FILENO, STDOUT_FILENO) < 0)
    {
      // MPI is not available to report the failure or abort the job yet.
      std::perror("Cannot reserve standard output for replies");
      std::exit(EXIT_FAILURE);
    }
  return Reply_Stream(output, boost::iostreams::close_handle);
}
}

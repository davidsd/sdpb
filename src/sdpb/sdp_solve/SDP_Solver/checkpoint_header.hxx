#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <istream>
#include <string>

namespace Sdpb
{
// The first line of each file of a binary checkpoint.
//
// The files of SDPB 3.1.0 and earlier begin with the first matrix instead.
// They have one copy of y for each block of the process, where format 2 has
// one y for each process.
inline std::string checkpoint_header()
{
  return "SDPB checkpoint, format 2\n";
}

// Reads the header. Throws if the file has another format.
inline void check_checkpoint_header(std::istream &checkpoint_stream)
{
  std::string found(checkpoint_header().size(), ' ');
  checkpoint_stream.read(found.data(), std::streamsize(found.size()));
  if(!checkpoint_stream.good() || found != checkpoint_header())
    SDPB_RUNTIME_ERROR(
      "This version of SDPB can't read this binary checkpoint. It is damaged, "
      "or another version wrote it, e.g. 3.1.0 or earlier. To go on from it, "
      "load it with the version that wrote it, write a text checkpoint "
      "(--writeSolution=x,y,X,Y or x,X,Y for SDPA), and pass that folder with "
      "--initialCheckpointDir. Give a new folder with --checkpointDir: the "
      "files of the old checkpoint would stop a later restart.");
}
}

#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/solve/Solution.hxx"

#include <string>

namespace Sdpb
{
// The lines of standard output, JSON objects

// The first one, when the SDP is in memory
std::string header(const std::string &matrix_label, int64_t size);

// For a line that isn't a request
std::string error_reply(size_t number, const std::string &message);

struct Answer
{
  size_t number;
  // The line as it was read
  const std::string &request;
  // cold, warm_start or the checkpoint
  std::string start;
  const Solution_Summary &solution;
  // The matrix at the functional of the solve, the entries for its pairs
  Matrix M;
  // Its dual matrix, full
  Matrix P;
};
std::string reply(const Answer &answer);
}

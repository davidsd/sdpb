#pragma once

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace Sdpb
{
// What an iteration could not do at the precision in use
enum class Precision_Failure_Reason
{
  cholesky_X,
  cholesky_Y,
  cholesky_schur,
  cholesky_Q,
  primal_jump,
  dual_jump,
  // Only if it was computed with fewer bits than the working precision. Then it
  // is computed again with all of them, so this never ends a solve.
  search_direction,
};

// The reason as written to request.json, e.g. "cholesky_X".
// Programs that read request.json rely on these words.
std::string to_string(Precision_Failure_Reason reason);

struct Precision_Failure
{
  Precision_Failure_Reason reason;
  // Global index of the block in the SDP, if one block failed
  std::optional<size_t> block;
  // The reason, if there is nothing more to say
  std::string detail;

  explicit Precision_Failure(const Precision_Failure_Reason reason,
                             const std::optional<size_t> block = std::nullopt,
                             const std::string &detail = {})
      : reason(reason),
        block(block),
        detail(detail.empty() ? to_string(reason) : detail)
  {}
};

// A numerical failure before the iterate was changed. The iteration can be
// repeated at higher precision. SDP_Solver::run() catches it.
// If all bits of the working precision can still help, then a function returns
// the Precision_Failure instead, see step_with_enough_bits().
struct Higher_Precision_Needed : std::runtime_error
{
  Precision_Failure failure;

  explicit Higher_Precision_Needed(Precision_Failure failure)
      : std::runtime_error(failure.detail), failure(std::move(failure))
  {}
  explicit Higher_Precision_Needed(const Precision_Failure_Reason reason,
                                   const std::optional<size_t> block
                                   = std::nullopt,
                                   const std::string &detail = {})
      : Higher_Precision_Needed(Precision_Failure(reason, block, detail))
  {}
};
}

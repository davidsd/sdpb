#pragma once
// Precision fall-back: a failure that too low a precision causes
// ends the call cleanly and resumably, instead of aborting it.
//
// A failed Cholesky decomposition of a block of X or Y, of a Schur complement
// block, or of Q is agreed on every rank (an AllReduce; a failure on one rank
// of a shared grid used to abort, or hang, the call). The step of the failing
// row is dropped, so x, X, y, Y are that row's start, and solve() writes
//   <checkpointDir>/fallback/iterate/       x, X, y, Y with every digit, as a
//                                           text checkpoint (it loads on any
//                                           rank layout, and X, Y load
//                                           symmetric)
//   <checkpointDir>/fallback/fallback.json  one line: reason, row, block,
//                                           precision, iterate, resumable
// with terminateReason = "precision fallback requested" in out.txt, and sdpb
// exits with code 3 (exit_code below). The driver sdpb_fallback
// (src/sdpb/sdpb_fallback, installed next to sdpb) reruns the call from that
// iterate at the next rung of a precision ladder: GMP and Elemental fix the
// precision once per process, so a new rung is a new MPI job.
//
// Reasons: cholesky_X, cholesky_Y (a block of X or Y), cholesky_schur (a
// Schur complement block; block = its index in the SDP), cholesky_Q.

#include <El.hpp>

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <sstream>
#include <string>

namespace precision_fallback
{
  // Thrown after all ranks agree to discard the current step.
  struct Cholesky_Failure : std::exception
  {
    const char *what() const noexcept override { return "Cholesky failed"; }
  };

  // sdpb's exit code when the call ended with a fallback request
  constexpr int exit_code = 3;

  struct Request
  {
    bool requested = false;
    std::string reason;
    int64_t row = 0;
    // index of the failed block in the SDP, or -1 (Q)
    int64_t block = -1;
    std::string detail;
  };

  inline Request &request()
  {
    static Request r;
    return r;
  }
  // The row SDP_Solver::run() is in (1-based, this launch)
  inline int64_t &current_row()
  {
    static int64_t r = 0;
    return r;
  }
  // Where solve() writes the request: the call's <checkpointDir>/fallback,
  // set by main() or by the current resident solve
  inline std::filesystem::path &dir()
  {
    static std::filesystem::path d;
    return d;
  }
  // True once any solve of this process ended with a request (main()'s exit
  // code)
  inline bool &any_requested()
  {
    static bool v = false;
    return v;
  }

  // Record a failure agreed on every rank (callers have done the AllReduce)
  inline void
  fire(const std::string &reason, const int64_t block = -1,
       const std::string &detail = "")
  {
    auto &r = request();
    if(r.requested)
      return;
    r.requested = true;
    r.reason = reason;
    r.row = current_row();
    r.block = block;
    r.detail = detail;
    any_requested() = true;
  }

  // Failures of block Cholesky decompositions, collected while collecting()
  // is true instead of thrown: cholesky_decomposition() sets a harmless
  // identity factor and carries on, so that every rank reaches the
  // AllReduce in agree_block_failure().
  inline bool &collecting()
  {
    static bool v = false;
    return v;
  }
  // 1 + the largest global block index that failed on this rank, 0 if none
  inline int &local_failed_block()
  {
    static int b = 0;
    return b;
  }
  inline void note_block_failure(const size_t global_block_index)
  {
    local_failed_block()
      = std::max(local_failed_block(), int(global_block_index) + 1);
  }
  // Collective: the failed block + 1 agreed on every rank, 0 if none; clears
  // the local record. (int, not int64_t: El maps long to MPI_LONG_INT, a
  // value-index pair, on which MPI_MAX is not defined.)
  inline int agree_block_failure()
  {
    const int b = local_failed_block();
    local_failed_block() = 0;
    return El::mpi::AllReduce(b, El::mpi::MAX, El::mpi::COMM_WORLD);
  }

  inline std::string json_escape(const std::string &s)
  {
    std::string out;
    for(const char c : s)
      {
        if(c == '\n')
          {
            out += "\\n";
            continue;
          }
        if(c == '"' || c == '\\')
          out += '\\';
        out += c;
      }
    return out;
  }

  // The one-line machine-readable reason
  inline std::string
  reason_line(const Request &r, const size_t precision,
              const std::filesystem::path &iterate, const bool resumable)
  {
    std::ostringstream os;
    os << "{\"reason\": \"" << r.reason << "\", \"row\": " << r.row
       << ", \"block\": " << r.block << ", \"precision\": " << precision
       << ", \"iterate\": \""
       << (resumable ? json_escape(iterate.string()) : std::string())
       << "\", \"resumable\": " << (resumable ? "true" : "false");
    if(!r.detail.empty())
      os << ", \"detail\": \"" << json_escape(r.detail) << "\"";
    os << "}";
    return os.str();
  }
}

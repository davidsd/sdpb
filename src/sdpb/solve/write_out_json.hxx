#pragma once

#include "SDPB_Parameters.hxx"
#include "save_solution.hxx"
#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"
#include "sdpb/sdpb_version.hxx"

#include <El.hpp>
#include <sys/resource.h>

#include <chrono>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>

namespace Sdpb
{
// Peak resident set size of this process, in bytes
inline size_t max_rss_bytes()
{
  rusage usage{};
  SDPB_ASSERT(getrusage(RUSAGE_SELF, &usage) == 0, "getrusage() failed");
#ifdef __APPLE__
  // bytes on macOS
  return static_cast<size_t>(usage.ru_maxrss);
#else
  // kilobytes on Linux
  return static_cast<size_t>(usage.ru_maxrss) * 1024;
#endif
}

// ISO 8601 in UTC, e.g. "2026-12-05T13:45:00Z"
inline std::string
to_iso_8601_utc(const std::chrono::system_clock::time_point &time)
{
  const std::time_t t = std::chrono::system_clock::to_time_t(time);
  std::tm tm{};
  gmtime_r(&t, &tm);
  std::ostringstream os;
  os << std::put_time(&tm, "%Y-%m-%dT%H:%M:%SZ");
  return os.str();
}

// The two parts of primalError, for the SDPB solver: |P| (P-err in the log
// and iterations.json, P = sum_p A_p x_p - X) and |p| (p-err, p = b - B^T x).
// The SDPA solver has only primalError.
inline void
write_primal_error_parts(Json_PrettyWriter &writer, const SDP_Solver &solver)
{
  writer.Key("primalErrorMatrix");
  writer.BigFloat(solver.primal_error_P);
  writer.Key("primalErrorVector");
  writer.BigFloat(solver.primal_error_p);
}
inline void
write_primal_error_parts(Json_PrettyWriter &, const Sdpb::Sdpa::SDP_Solver &)
{}

// Write out.json: out.txt's fields and information about the run.
// Collective: every rank must call it, rank 0 writes the file.
// The file is written last of all outputs, and in one step (rename), so that
// out.json exists only if the run finished and wrote all its files
// (prepare_out_directory() removes an earlier one).
template <class TSolver>
void write_out_json(
  const TSolver &solver, const SDP_Solver_Terminate_Reason &terminate_reason,
  const int64_t &runtime_seconds,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time,
  const SDPB_Parameters &parameters, const Environment &env)
{
  if(parameters.out_directory.empty())
    return;

  // Peak memory: the largest process, and the largest sum over a node's
  // processes. The sum is an upper bound on the node's peak: the processes
  // may peak at different times, and memory shared by processes counts once
  // per process.
  const size_t rss = max_rss_bytes();
  const size_t max_rss_per_process
    = El::mpi::AllReduce(rss, El::mpi::MAX, El::mpi::COMM_WORLD);
  const size_t node_rss
    = El::mpi::AllReduce(rss, El::mpi::SUM, env.comm_shared_mem);
  const size_t max_rss_per_node
    = El::mpi::AllReduce(node_rss, El::mpi::MAX, El::mpi::COMM_WORLD);

  if(El::mpi::Rank() != 0)
    return;

  const auto end_time = std::chrono::system_clock::now();
  const auto elapsed = std::chrono::high_resolution_clock::now() - start_time;
  const auto start_system_time
    = end_time
      - std::chrono::duration_cast<std::chrono::system_clock::duration>(
        elapsed);

  const auto &out_directory = parameters.out_directory;
  const auto path = out_directory / "out.json";
  auto tmp_path = path;
  tmp_path += ".tmp";
  {
    std::ofstream ofs(tmp_path);
    SDPB_ASSERT(ofs.good(), "Cannot write to: ", tmp_path);
    rapidjson::OStreamWrapper ows(ofs);
    Json_PrettyWriter writer(ows);
    writer.SetIndent(' ', 2);

    std::ostringstream message;
    message << terminate_reason;

    writer.StartObject();
    writer.Key("terminateReason");
    writer.String(terminate_reason_name(terminate_reason).c_str());
    writer.Key("terminateMessage");
    writer.String(message.str().c_str());
    writer.Key("primalObjective");
    writer.BigFloat(solver.primal_objective);
    writer.Key("dualObjective");
    writer.BigFloat(solver.dual_objective);
    writer.Key("dualityGap");
    writer.BigFloat(solver.duality_gap);
    writer.Key("primalError");
    writer.BigFloat(primal_error(solver));
    write_primal_error_parts(writer, solver);
    writer.Key("dualError");
    writer.BigFloat(solver.dual_error);
    writer.Key("runtimeSeconds");
    writer.Int64(runtime_seconds);
    writer.Key("startTime");
    writer.String(to_iso_8601_utc(start_system_time).c_str());
    writer.Key("endTime");
    writer.String(to_iso_8601_utc(end_time).c_str());
    writer.Key("sdpbVersion");
    writer.String(SDPB_VERSION_STRING);
    writer.Key("commandLine");
    writer.StartArray();
    for(const auto &arg : parameters.command_arguments)
      writer.String(arg.c_str());
    writer.EndArray();
    writer.Key("mpiProcesses");
    writer.Int(El::mpi::Size());
    writer.Key("nodes");
    writer.Int(env.num_nodes());
    writer.Key("maxRssPerProcessBytes");
    writer.Uint64(max_rss_per_process);
    writer.Key("maxRssPerNodeBytes");
    writer.Uint64(max_rss_per_node);
    writer.EndObject();
    ofs << '\n';
    ofs.close();
    SDPB_ASSERT(ofs.good(), "Error when writing to: ", tmp_path);
  }
  std::filesystem::rename(tmp_path, path);
}
}

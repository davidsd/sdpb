#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>

namespace Sdpb
{
// Process 0 writes out.txt. Existing launchers treat it as the answer, even
// after a failed launch: it gets its name only when all other files of the
// solution are written.
// Collective.
inline void
write_out_txt(const Solution_Summary &solution, const int64_t &runtime_seconds,
              const SDPB_Parameters &parameters)
{
  const auto &out_directory = parameters.out_directory;
  if(out_directory.empty())
    return;
  mpi::Barrier(mpi::COMM_WORLD);
  if(mpi::Rank() != 0)
    return;
  if(parameters.verbosity >= Verbosity::regular)
    std::cout << "Saving solution to      : " << out_directory << '\n';
  const auto output_path = out_directory / "out.txt.tmp";
  std::ofstream out_stream(output_path);
  set_stream_precision(out_stream);
  out_stream << "terminateReason = \"" << solution.terminate_reason << "\";\n"
             << "primalObjective = " << solution.primal_objective << ";\n"
             << "dualObjective   = " << solution.dual_objective << ";\n"
             << "dualityGap      = " << solution.duality_gap << ";\n"
             << "primalError     = " << solution.primal_error << ";\n"
             << "dualError       = " << solution.dual_error << ";\n"
             << "Solver runtime  = " << runtime_seconds << ";\n";
  // A full disk can show only here
  out_stream.close();
  SDPB_ASSERT(out_stream.good(), "Error when writing to: ", output_path);
  std::filesystem::rename(output_path, out_directory / "out.txt");
}
}

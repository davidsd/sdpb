#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <El.hpp>

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>

namespace Sdpb
{
// Rank 0 writes out.txt. Unlike out.json, it is written after every timing
// run, even one that is not final.
inline void
write_out_txt(const Solution_Summary &solution, const int64_t &runtime_seconds,
              const SDPB_Parameters &parameters)
{
  const auto &out_directory = parameters.out_directory;
  if(out_directory.empty() || El::mpi::Rank() != 0)
    return;
  if(parameters.verbosity >= Verbosity::regular)
    {
      std::cout << "Saving solution to      : " << out_directory << '\n';
    }
  create_directories(out_directory);
  const auto output_path = out_directory / "out.txt";
  std::ofstream out_stream(output_path);
  set_stream_precision(out_stream);
  out_stream << "terminateReason = \"" << solution.terminate_reason << "\";\n"
             << "primalObjective = " << solution.primal_objective << ";\n"
             << "dualObjective   = " << solution.dual_objective << ";\n"
             << "dualityGap      = " << solution.duality_gap << ";\n"
             << "primalError     = " << solution.primal_error << ";\n"
             << "dualError       = " << solution.dual_error << ";\n"
             << "Solver runtime  = " << runtime_seconds << ";\n";
  SDPB_ASSERT(out_stream.good(), "Error when writing to: ", output_path);
}
}

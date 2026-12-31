#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>

namespace Sdpb
{
// objectives.json of an SDP (a directory or a zip archive)
void read_objectives(const std::filesystem::path &sdp_path,
                     BigFloat &objective_const, Matrix &dual_objective_b,
                     Timers &timers);
}

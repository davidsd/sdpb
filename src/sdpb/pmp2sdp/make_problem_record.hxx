#pragma once

#include "Output_SDP/Output_SDP.hxx"
#include "Pmp2sdp_Parameters.hxx"
#include "sdpb/pmp/PMP_Info.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include <filesystem>
#include <string>
#include <vector>

namespace Sdpb
{
// For Output_SDP::points: the rule, and the options that change its points
std::string describe_points(const Pmp2sdp_Parameters &parameters);

// What a state of the SDP refers to, for control.json. Rank 0.
// pvm_infos holds all blocks in index order.
Problem_Record make_problem_record(const Output_SDP &sdp,
                                   const std::vector<PVM_Info> &pvm_infos);
}

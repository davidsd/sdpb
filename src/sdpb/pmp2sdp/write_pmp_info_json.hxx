#pragma once

#include "Reused_SDP.hxx"
#include "sdpb/pmp/PMP_Info.hxx"

#include <ostream>
#include <vector>

namespace Sdpb
{
// All ranks' blocks on rank 0, by block index. A block that no rank has (one
// reused from an old SDP) is left empty. Collective.
std::vector<PVM_Info> gather_pmp_info(const PMP_Info &pmp_info);

// Writes pmp_info.json, on rank 0. pmp_info: all blocks. If reuse is given,
// the entries of the reused blocks are copied from the old SDP.
void write_pmp_info_json(std::ostream &output_stream,
                         const std::vector<PVM_Info> &pmp_info,
                         const Reused_SDP *reuse = nullptr);
}

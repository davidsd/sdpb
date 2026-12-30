#pragma once

#include "sdpb/pmp/PMP_Info.hxx"

#include <ostream>
#include <vector>

namespace Sdpb
{
// All ranks' blocks on rank 0, by block index. Collective.
std::vector<PVM_Info> gather_pmp_info(const PMP_Info &pmp_info);

// Writes pmp_info.json, on rank 0. pmp_info: all blocks.
void write_pmp_info_json(std::ostream &output_stream,
                         const std::vector<PVM_Info> &pmp_info);
}

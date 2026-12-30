#pragma once

#include "write_sdp.hxx"

namespace Sdpb
{
void print_matrix_sizes(
  const int &rank, const std::vector<El::BigFloat> &dual_objective_b,
  const std::vector<Dual_Constraint_Group> &dual_constraint_groups);
}

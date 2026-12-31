#pragma once

#include "sdpb/matrix/Q_Cholesky.hxx"

#include <variant>

namespace Sdpb::Sdpa
{
// The Schur complement S_pq = Tr(F_p X^-1 F_q Y) can be formed in two ways:
// - from P: S = P^T P, where column p of P has the entries of L_X^-1 F_p L_Y;
// - from the nonzeros of F: S_pq = Tr(F_p U_q), where U_q = X^-1 F_q Y and F_p
//   is earlier in the order of ranges, then by increasing nonzero count.
// The terms of the second way take longer, but they are few if F is sparse.
struct From_Nonzeros_Of_F
{
  int64_t columns_per_range;
};
// The first way has as much of P at a time as the limits allow
using S_Method = std::variant<From_Nonzeros_Of_F, Q_Cholesky::P_Memory_Limits>;
}

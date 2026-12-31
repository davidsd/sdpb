#pragma once

namespace Sdpb
{
// Which side ends the solve with a jump at the point after a step, see
// --detectPrimalFeasibleJump and --detectDualFeasibleJump. A full step on one
// side makes its equations hold, also after all later steps, whatever their
// length.
//
// If the other side has an objective, the solve ends at the full step. If it
// has none, the question is whether it has a point at all. The primal objective
// of any primal point is at least the dual objective of any dual point. So a
// point of one side shows that the other side has none if primal objective <
// dual objective, and otherwise it shows nothing. Then the solver goes on.
struct Jumps
{
  bool primal = false, dual = false;
};
}

#pragma once

#include "../Dual_Constraint_Group.hxx"
#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <functional>
#include <optional>
#include <vector>

namespace Sdpb
{
// Whether solving the program for a component of the functional changes its
// polynomials: not without a normalization, nor for (1, 0, ..., 0)
bool is_nontrivial(const std::optional<std::vector<BigFloat>> &normalization);

// Is the objective exactly proportional to the normalization?
// m is the index of a nonzero component of the normalization.
bool is_constant_objective(const std::vector<BigFloat> &objective,
                           const std::vector<BigFloat> &normalization,
                           size_t m);

// Takes the block made from pmp.matrices[i]
using Block_Sink
  = std::function<void(size_t i, Dual_Constraint_Group &&group)>;

// Converts this rank's matrices in their order, and gives each block to sink
// before it makes the next one. sink may change or free the matrix it has
// got the block of.
// A rank working alone can ask read_more to append another source after
// each batch, until it returns false. Teams need all matrices up front.
// normalization: the one to solve for; nullptr for (1, 0, ..., 0).
// Collective over pmp.group_comm, whose ranks help each other with the
// expensive matrices. The blocks do not depend on that, nor on num_threads.
void convert_blocks(const Polynomial_Matrix_Program &pmp,
                    const std::vector<BigFloat> *normalization,
                    size_t num_threads, Timers &timers, const Block_Sink &sink,
                    const std::function<bool()> &read_more = {});
}

#pragma once

#include "sdpb/matrix/Cholesky_Factor.hxx"

#include <cstddef>
#include <vector>

namespace Sdpb
{
// Add to the upper triangle of sum: weight P^T H^-1 P, H = L L^T, on the available
// threads. P becomes L^-1 P. Entries below the diagonal are unchanged.
void add_gram_term(const Cholesky_Factor &factor, const BigFloat &weight,
                   Matrix &P, Matrix &sum);

// Add the upper triangle of the sender's sum to the owner's symmetric
// block. Column j goes to position[support[j]]. Only the sender and the
// owner need to call this, in the same order.
void add_contribution(int sender, int owner,
                      const std::vector<size_t> &support,
                      const std::vector<size_t> &position, const Matrix &sum,
                      Matrix &G);
}

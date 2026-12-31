#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

namespace Sdpb
{
// block_info_<i>.json
struct SDP_Block_Size
{
  // The block is a symmetric dim x dim matrix of polynomials ...
  size_t dim = 0;
  // ... sampled at num_points points
  size_t num_points = 0;
};

// objectives.json and normalization.json: maximize constant + b.y
struct SDP_Objective
{
  BigFloat constant;
  // Of length N, the number of the variables y
  std::vector<BigFloat> b;
  // Of length N+1, not all zeros: with it, a Solution also has the vector z
  // with normalization.z = 1. y is z without the component where
  // |normalization| is largest (the first one of them).
  std::optional<std::vector<BigFloat>> normalization;
};

// block_data_<i>.json: the constraints Tr(A_p Y) + (B y)_p = c_p of a block,
// see (2.2) in the SDPB Manual.
// p stands for (s, r, k): 0 <= s < dim, 0 <= r <= s, 0 <= k < num_points, in
// this order (k changes fastest). So there are
// P = num_points * dim*(dim+1)/2 of them.
struct SDP_Block
{
  // P x N
  Matrix B;
  // Of length P
  std::vector<BigFloat> c;
  // The two matrices (parity 0, 1) that define A_p: column k is the bilinear
  // basis at sample point k. Their sizes are
  //   (num_points+1)/2 x num_points and num_points/2 x num_points
  // (rounded down).
  std::array<Matrix, 2> bilinear_bases;
};

// An SDP that solve() gets from the program, instead of a directory written
// by pmp2sdp.
//
// If one of these functions throws on one process, solve() throws on all.
class SDP_Source
{
public:
  SDP_Source() = default;
  virtual ~SDP_Source() = default;

  // Prevent copying through the base class, which would leave out the
  // derived class's data
  SDP_Source(const SDP_Source &other) = delete;
  SDP_Source(SDP_Source &&other) = delete;
  SDP_Source &operator=(const SDP_Source &other) = delete;
  SDP_Source &operator=(SDP_Source &&other) = delete;

  // Called once per solve on every process, with the same result
  [[nodiscard]] virtual std::vector<SDP_Block_Size> block_sizes() const = 0;
  [[nodiscard]] virtual SDP_Objective objective() const = 0;

  // Block i of block_sizes(). Called once per solve for each block, on the
  // process that the block belongs to: one call at a time, on the thread that
  // called solve(), in increasing order of i. Not collective: the other
  // processes make other blocks meanwhile, or none.
  [[nodiscard]] virtual SDP_Block read_block(size_t i) const = 0;
};
}

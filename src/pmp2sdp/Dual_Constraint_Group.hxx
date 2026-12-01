#pragma once

// Dual_Constraint_Group represents a set of constraints of the form
//
//   Tr(A_p Y) + (B y)_p = c_p
//
// for a fixed j in the definition of SDP above. Here p corresponds to
//
//   p <-> (r,s,k) where 0 <= s < dim,
//                       0 <= r <= s,
//                       0 <= k <= degree
//
//   0 <= p < (degree+1)*dim*(dim+1)/2 = P'
//
// The constraints of a full SDP can be thought of as a collection of
// Dual_Constraint_Groups labeled by 0<=j<J.
//
// Dual_Constraint_Group's are currently only used as an intermediate
// data structure between the polynomial matrices defining an PMP and a
// full SDP.  By directly combining Dual_Constraint_Groups into an SDP
// using sdpFromDual_Constraint_Groups, it is possible to define slightly
// more general optimization problems than those produced by
// bootstrapSDP.  Perhaps this level of generality will be useful in
// the future.
//

#include "pmp/Polynomial_Vector_Matrix.hxx"
#include "sdpb_util/boost_serialization.hxx"

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/vector.hpp>

#include <optional>
#include <limits>

// In a streamed block, a zero polynomial contributes exactly K zeros in
// one column, both before and after interpolation. Store a segment of K
// samples only for polynomials with a nonzero coefficient. The offset
// table is column-major like the binary block.
struct Sampled_Segments
{
  size_t width, pairs, length;
  std::vector<size_t> offsets;
  std::vector<El::BigFloat> values;

  explicit Sampled_Segments(const Polynomial_Vector_Matrix &m);
  static constexpr size_t absent = std::numeric_limits<size_t>::max();
  size_t offset(size_t pair, size_t column) const
  {
    return offsets[column * pairs + pair];
  }
};

class Dual_Constraint_Group
{
public:
  size_t block_index{};
  size_t dim{};
  size_t num_points{};

  // constraint_matrix = B, a P'xN Matrix
  El::Matrix<El::BigFloat> constraint_matrix;

  std::optional<Sampled_Segments> segments;

  size_t matrix_width() const
  {
    return segments ? segments->width : size_t(constraint_matrix.Width());
  }
  // Start of one polynomial's samples, nullptr for a structural zero.
  El::BigFloat *sample_segment(size_t pair, size_t column)
  {
    if(!segments)
      return constraint_matrix.Buffer(pair * num_points, column);
    const size_t offset = segments->offset(pair, column);
    return offset == Sampled_Segments::absent ? nullptr
                                              : segments->values.data() + offset;
  }

  // constraint_constants = c, a vector of length P'
  std::vector<El::BigFloat> constraint_constants;

  // bilinear_bases is a vector of Matrices encoding the v_{b,k}
  // entering the constraint matrices A_p, as described
  // above. `bilinear_bases' here has the structure of
  // `bilinear_bases[j]' above for some fixed j.
  std::array<El::Matrix<El::BigFloat>, 2> bilinear_bases;

  // Two-set encoding (pmp2sdp --encodingPoints): decimal digits the rows
  // lose in the step from the approximation points to the encoding points
  // (estimate, see two_set_encoding.cxx); not written to the SDP.
  double encoding_digits_lost = 0;

  // Digits lost to cancellation in the rows moved to x = infinity
  // (pmp2sdp --reducedPrefactorNodesAtInfinity); not written to the SDP.
  double nodes_at_infinity_digits_lost = 0;

  // Two-set encoding: the block's scale in the default encoding, for
  // the start scale of SDPB (encoding_start_scale.cxx). log2 of the largest
  // |entry| of each column of [c | B] (NaN for a zero column), and log2 of
  // the median over sample points of the even bilinear basis' squared norm
  // (the size of A_p). Recorded before the re-encoding (and, for blocks of
  // degree 0, before scale_degree_0_blocks); not written to the SDP.
  std::vector<double> default_column_log2;
  double default_basis_log2 = 0;

  Dual_Constraint_Group() = default;
  // num_nodes_at_infinity > 0: see nodes_at_infinity.cxx
  // sampling_comm: the ranks that sample B and c together, this rank holding m (the others call
  // help_sample_constraints for it, in the same order)
  Dual_Constraint_Group(const size_t &Block_index,
                        const Polynomial_Vector_Matrix &m,
                        size_t num_nodes_at_infinity = 0,
                        const El::mpi::Comm &sampling_comm
                        = El::mpi::COMM_SELF, bool stream = false);
};

// A rank of the group that does not hold the block: its share of the columns
void help_sample_constraints(const El::mpi::Comm &comm, int owner);

// The second step of the two-set encoding (two_set_encoding.cxx): rewrite a
// block written at its approximation points (rows sigma_k R(x_k)) at the
// given encoding points and scalings, with bilinear bases by recurrence.
// Returns the estimated decimal digits lost.
double reencode_dual_constraint_group(
  Dual_Constraint_Group &group,
  const std::vector<El::BigFloat> &approximation_points,
  const std::vector<El::BigFloat> &approximation_scalings,
  const std::vector<El::BigFloat> &encoding_points,
  const std::vector<El::BigFloat> &encoding_scalings,
  const std::array<size_t, 2> &basis_sizes);

// The scale of the blocks of degree 0 under the two-set encoding
// (scale_degree_0_blocks.cxx): the rows of B and c of every degree-0 block
// (one sample point) are multiplied by the power of 2 that brings their
// largest |entry|, over b^2 (b its bilinear basis), nearest to the median,
// over the re-encoded blocks of all ranks, of their largest |entry| (an
// equivalent constraint; the basis is unchanged).  Its sample scalings are
// multiplied by the same power, so pmp_info.json stays consistent with the
// rows.  The counts and exponents are over all ranks.
struct Degree_0_Scaling
{
  El::Int num_degree_0 = 0;
  El::Int num_reencoded = 0;
  // Blocks multiplied by 2^e with e != 0, and the range of e (if
  // num_degree_0 > 0 and num_reencoded > 0)
  El::Int num_scaled = 0;
  El::Int min_exponent = 0, max_exponent = 0;
  // Median of log2(largest |entry|) over the re-encoded blocks
  double median_log2 = 0;
};
// groups[i] must be the block of matrices[i]; comm: the ranks that hold the
// blocks (collective).
Degree_0_Scaling
scale_degree_0_blocks(std::vector<Dual_Constraint_Group> &groups,
                      std::vector<Polynomial_Vector_Matrix> &matrices,
                      const El::mpi::Comm &comm = El::mpi::COMM_WORLD);
// The median of the given values (the even case: the mean of the two middle
// ones).
double median_log2_max_abs(std::vector<double> values);

// log2 of the largest |entry| of each column of [c | B] (NaN for a
// zero column), and log2 of the median over sample points of the even
// bilinear basis' squared norm (encoding_start_scale.cxx).
std::vector<double> column_log2_max_abs(const Dual_Constraint_Group &group);
double basis_log2_scale(const El::Matrix<El::BigFloat> &even_basis);

// Two-set encoding: the exponents e_b (one per block, all blocks,
// the same on every rank) such that SDPB's start X_b = Omega_p 2^e_b 1,
// Y_b = Omega_d 2^-e_b 1 on the two-set SDP corresponds to X = Omega_p 1,
// Y = Omega_d 1 on the default encoding (see encoding_start_scale.cxx).
struct Encoding_Start_Scale
{
  std::vector<int64_t> log2_factor;
  // over the blocks, in decimal orders of magnitude
  double min_log10 = 0, median_log10 = 0, max_log10 = 0;
};
Encoding_Start_Scale
encoding_start_scale(const std::vector<Dual_Constraint_Group> &groups,
                     size_t num_blocks,
                     const El::mpi::Comm &comm = El::mpi::COMM_WORLD);
// the same, a block at a time: block_start_scale is a block's e_b
// (none if it has no default scale or no column nonzero in both encodings:
// e_b = 0), and reduce_start_scale (collective) sums the ranks' e_b by
// global block index (local: num_blocks entries, 0 for other ranks' blocks).
std::optional<int64_t> block_start_scale(const Dual_Constraint_Group &group);
Encoding_Start_Scale
reduce_start_scale(const std::vector<int64_t> &local,
                   const El::mpi::Comm &comm = El::mpi::COMM_WORLD);


// Replace the rows of the num_nodes_at_infinity largest sample points of a
// block with a reduced prefactor by conditions at x = infinity.
void apply_nodes_at_infinity(Dual_Constraint_Group &group,
                             const Polynomial_Vector_Matrix &m,
                             size_t num_nodes_at_infinity);

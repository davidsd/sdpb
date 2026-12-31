#pragma once

#include "Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"

#include <filesystem>
#include <utility>
#include <vector>

namespace Sdpb
{
struct PVM_Info
{
  int block_index = -1;
  std::filesystem::path block_path;
  // See Polynomial_Vector_Matrix; may be empty
  std::string label;
  size_t dim = 0;
  std::optional<Closed_Interval> interval;
  Damped_Rational prefactor;
  Damped_Rational reduced_prefactor;
  std::vector<BigFloat> sample_points;
  std::vector<BigFloat> sample_scalings;
  std::vector<BigFloat> reduced_sample_scalings;
  // See Polynomial_Vector_Matrix; may be empty
  std::vector<BigFloat> encoding_scaling_factors;

  PVM_Info() = default;

  PVM_Info(const Polynomial_Vector_Matrix &pvm, int block_index,
           std::filesystem::path block_path)
      : block_index(block_index),
        block_path(std::move(block_path)),
        label(pvm.label),
        dim(pvm.polynomials.Height()),
        interval(pvm.interval),
        prefactor(pvm.prefactor),
        reduced_prefactor(pvm.reduced_prefactor),
        sample_points(pvm.sample_points),
        sample_scalings(pvm.sample_scalings),
        reduced_sample_scalings(pvm.reduced_sample_scalings),
        encoding_scaling_factors(pvm.encoding_scaling_factors)
  {
    // The points of the SDP's rows, with the same scalings for B, c and the
    // bilinear bases
    if(!pvm.encoding_points.empty())
      {
        sample_points = pvm.encoding_points;
        sample_scalings = pvm.encoding_scalings;
        reduced_sample_scalings = pvm.encoding_scalings;
      }
  }

  void validate() const
  {
    SDPB_ASSERT(block_index >= 0, SDPB_DEBUG_STRING(block_index));
    SDPB_ASSERT(!block_path.empty());
    SDPB_ASSERT(dim > 0);
    const auto num_points = sample_points.size();
    SDPB_ASSERT_EQUAL(num_points, sample_scalings.size());
    SDPB_ASSERT_EQUAL(num_points, reduced_sample_scalings.size());
    SDPB_ASSERT(encoding_scaling_factors.empty()
                  || encoding_scaling_factors.size() == num_points,
                SDPB_DEBUG_STRING(encoding_scaling_factors.size()),
                SDPB_DEBUG_STRING(num_points));
  }

  void validate(const size_t num_blocks) const
  {
    validate();
    SDPB_ASSERT(block_index < num_blocks, SDPB_DEBUG_STRING(block_index),
           SDPB_DEBUG_STRING(num_blocks));
  }
};

struct PMP_Info
{
  // Total number of blocks
  size_t num_blocks;
  // Blocks stored on the current rank
  std::vector<PVM_Info> blocks;

  explicit
  PMP_Info(const size_t num_blocks, const std::vector<PVM_Info> &blocks)
      : num_blocks(num_blocks), blocks(blocks)
  {}

  explicit PMP_Info(const Polynomial_Matrix_Program &pmp)
      : num_blocks(pmp.num_matrices)
  {
    const auto num_local_blocks = pmp.matrix_index_local_to_global.size();
    blocks.reserve(num_local_blocks);
    for(size_t i = 0; i < num_local_blocks; ++i)
      {
        blocks.emplace_back(pmp.matrices.at(i),
                            pmp.matrix_index_local_to_global.at(i),
                            pmp.block_paths.at(i));
      }
  }
};
}

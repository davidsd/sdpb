#include "../Block_Info.hxx"
#include "block_costs.hxx"
#include "matrix_sizes.hxx"
#include "read_block_info.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

// Constructors

Block_Info::Block_Info(const Environment &env,
                       const std::vector<size_t> &dimensions,
                       const std::vector<size_t> &num_points,
                       const std::vector<Block_Cost> &block_costs,
                       const size_t &proc_granularity,
                       const Verbosity &verbosity)
    : Abstract_Block_Info(
        env, block_costs, proc_granularity,
        [&dimensions, &num_points](std::ostream &os,
                                   const size_t block_index) -> auto & {
          return os << block_index << "(" << dimensions[block_index] << ","
                    << num_points[block_index] << ")";
        },
        verbosity),
      dimensions(dimensions),
      num_points(num_points)
{
  SDPB_ASSERT_EQUAL(dimensions.size(), num_points.size());
  SDPB_ASSERT_EQUAL(dimensions.size(), block_costs.size());
}

Block_Info
Block_Info::create(const Environment &env, const fs::path &sdp_path,
                   const fs::path &block_timings_path,
                   const size_t &proc_granularity, const Verbosity &verbosity)
{
  std::vector<size_t> dimensions;
  std::vector<size_t> num_points;
  read_block_info(sdp_path, dimensions, num_points);
  if(block_timings_path.empty())
    {
      const auto dual_dimension = read_dual_dimension(env, sdp_path);
      return create(env, dimensions, num_points, dual_dimension,
                    proc_granularity, verbosity);
    }
  return create(env, dimensions, num_points, block_timings_path,
                proc_granularity, verbosity);
}

Block_Info
Block_Info::create(const Environment &env, const fs::path &sdp_path,
                   const El::Matrix<int32_t> &block_timings,
                   const size_t &proc_granularity, const Verbosity &verbosity)
{
  std::vector<size_t> dimensions;
  std::vector<size_t> num_points;
  read_block_info(sdp_path, dimensions, num_points);
  return create(env, dimensions, num_points, block_timings, proc_granularity,
                verbosity);
}

Block_Info
Block_Info::create(const Environment &env,
                   const std::vector<size_t> &dimensions,
                   const std::vector<size_t> &num_points,
                   const fs::path &block_timings_path,
                   const size_t &proc_granularity, const Verbosity &verbosity)
{
  const auto block_costs
    = read_block_costs_from_timings(block_timings_path, dimensions.size());
  return Block_Info(env, dimensions, num_points, block_costs, proc_granularity,
                    verbosity);
}

Block_Info
Block_Info::create(const Environment &env,
                   const std::vector<size_t> &dimensions,
                   const std::vector<size_t> &num_points,
                   const El::Matrix<int32_t> &block_timings,
                   const size_t &proc_granularity, const Verbosity &verbosity)
{
  std::vector<Block_Cost> block_costs;
  SDPB_ASSERT_EQUAL(block_timings.Width(), 1);
  for(int64_t block = 0; block < block_timings.Height(); ++block)
    {
      block_costs.emplace_back(block_timings(block, 0), block);
    }
  return Block_Info(env, dimensions, num_points, block_costs, proc_granularity,
                    verbosity);
}

Block_Info
Block_Info::create(const Environment &env,
                   const std::vector<size_t> &dimensions,
                   const std::vector<size_t> &num_points,
                   const size_t &dual_dimension,
                   const size_t &proc_granularity, const Verbosity &verbosity)
{
  const auto block_costs = block_costs_from_dimensions(
    dimensions, num_points, dual_dimension, env.num_nodes());
  return Block_Info(env, dimensions, num_points, block_costs, proc_granularity,
                    verbosity);
}

// Matrix sizes

size_t Block_Info::get_schur_block_size(const size_t index) const
{
  return Sdpb::get_schur_block_size(dimensions, num_points, index);
}
std::vector<size_t> Block_Info::schur_block_sizes() const
{
  return Sdpb::schur_block_sizes(dimensions, num_points);
}
size_t Block_Info::get_bilinear_pairing_block_size(const size_t index,
                                                   const size_t parity) const
{
  return Sdpb::get_bilinear_pairing_block_size(dimensions, num_points, index,
                                           parity);
}
std::vector<size_t> Block_Info::bilinear_pairing_block_sizes() const
{
  return Sdpb::bilinear_pairing_block_sizes(dimensions, num_points);
}
size_t Block_Info::get_psd_matrix_block_size(const size_t index,
                                             const size_t parity) const
{
  return Sdpb::get_psd_matrix_block_size(dimensions, num_points, index, parity);
}
std::vector<size_t> Block_Info::psd_matrix_block_sizes() const
{
  return Sdpb::psd_matrix_block_sizes(dimensions, num_points);
}
size_t Block_Info::get_bilinear_bases_height(const size_t index,
                                             const size_t parity) const
{
  // see Dual_Constraint_Group code:
  const size_t degree = num_points.at(index) - 1;
  return (degree + parity) / 2 + 1 - parity;
}
size_t
Block_Info::get_bilinear_bases_width(const size_t index, const size_t) const
{
  return num_points.at(index);
}
}

#include "Solution.hxx"

#include "Solution_Data.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <utility>

namespace Sdpb
{
Solution::Solution(std::unique_ptr<Solution_Data> data)
    : _data(std::move(data))
{}
Solution::Solution(Solution &&other) noexcept = default;
Solution &Solution::operator=(Solution &&other) noexcept = default;
Solution::~Solution() = default;

const Solution_Data &Solution::data() const
{
  SDPB_ASSERT(_data != nullptr, "The Solution has been moved from");
  return *_data;
}
std::unique_ptr<Solution_Data> Solution::take_data() &&
{
  return std::move(_data);
}
void Solution::prepare_for_next_ope_request()
{
  _data->state.direction_accuracy = data().last_direction_accuracy;
}
Solution Solution::copy() const
{
  Solution result(std::make_unique<Solution_Data>(data()));
  static_cast<Solution_Summary &>(result) = *this;
  result.primal_error_matrix = primal_error_matrix;
  result.primal_error_vector = primal_error_vector;
  result.y = y;
  result.z = z;
  return result;
}
const std::vector<size_t> &Solution::block_indices() const
{
  return data().block_info.block_indices;
}
const Matrix &Solution::x(const size_t local_block) const
{
  return data().state.x.blocks.at(local_block);
}
const Matrix &Solution::X(const size_t local_block, const size_t parity) const
{
  SDPB_ASSERT(parity < 2, SDPB_DEBUG_STRING(parity));
  return data().state.X.blocks.at(2 * local_block + parity);
}
const Matrix &Solution::Y(const size_t local_block, const size_t parity) const
{
  SDPB_ASSERT(parity < 2, SDPB_DEBUG_STRING(parity));
  return data().state.Y.blocks.at(2 * local_block + parity);
}

namespace Sdpa
{
Solution::Solution(std::unique_ptr<Solution_Data> data)
    : _data(std::move(data))
{}
Solution::Solution(Solution &&other) noexcept = default;
Solution &Solution::operator=(Solution &&other) noexcept = default;
Solution::~Solution() = default;

const Solution_Data &Solution::data() const
{
  SDPB_ASSERT(_data != nullptr, "The Solution has been moved from");
  return *_data;
}
std::unique_ptr<Solution_Data> Solution::take_data() &&
{
  return std::move(_data);
}
Solution Solution::copy() const
{
  Solution result(std::make_unique<Solution_Data>(data()));
  static_cast<Solution_Summary &>(result) = *this;
  result.x = x;
  return result;
}
const std::vector<size_t> &Solution::block_indices() const
{
  return data().block_info.block_indices;
}
const Matrix &Solution::X(const size_t local_block) const
{
  return data().state.X.blocks.at(local_block);
}
const Matrix &Solution::Y(const size_t local_block) const
{
  return data().state.Y.blocks.at(local_block);
}
}
}

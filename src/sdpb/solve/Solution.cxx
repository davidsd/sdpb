#include "Solution.hxx"

#include "Solution_Data.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <utility>

namespace Sdpb
{
Solution::Solution(std::unique_ptr<const Solution_Data> data)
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
const std::vector<size_t> &Solution::block_indices() const
{
  return data().block_info.block_indices;
}
const Matrix &Solution::x(const size_t local_block) const
{
  return data().x.at(local_block);
}
const Matrix &Solution::X(const size_t local_block, const size_t parity) const
{
  SDPB_ASSERT(parity < 2, SDPB_DEBUG_STRING(parity));
  return data().X.at(2 * local_block + parity);
}
const Matrix &Solution::Y(const size_t local_block, const size_t parity) const
{
  SDPB_ASSERT(parity < 2, SDPB_DEBUG_STRING(parity));
  return data().Y.at(2 * local_block + parity);
}

namespace Sdpa
{
Solution::Solution(std::unique_ptr<const Solution_Data> data)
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

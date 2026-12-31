#include "SDP.hxx"
#include "parse_sdpa/parse_sdpa.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb::Sdpa
{
SDP::SDP(const std::filesystem::path &sdp_path, const Block_Info &block_info,
         Timers &timers)
    : sdp_block_F_0(block_info.block_dimensions, block_info.block_indices),
      primal_objective_c(block_info.primal_dimension, 1)
{
  Scoped_Timer read_timer(timers, "read_sdp");
  std::vector<bool> local(block_info.num_blocks());
  for(const auto index : block_info.block_indices)
    local.at(index) = true;
  if(block_info.shared_block.has_value())
    local.at(block_info.shared_block->index) = true;
  auto input = read_sdpa(sdp_path, [&](size_t b) { return local.at(b); });
  SDPB_ASSERT_EQUAL(input.c_objective.size(), block_info.primal_dimension);
  objective_const = input.objective_const;
  for(size_t i = 0; i < input.c_objective.size(); ++i)
    primal_objective_c.Set(i, 0, input.c_objective.at(i));

  sdp_block_F_0.set_zero();
  if(block_info.shared_block.has_value() && block_info.block_indices.empty())
    {
      auto &matrices = input.parsed_blocks.at(block_info.shared_block->index);
      matrices.erase(matrices.begin());
      shared_block_F = std::move(matrices);
    }
  for(const auto index : block_info.block_indices)
    {
      auto &F0 = sdp_block_F_0.blocks.at(sdp_blocks_F.size());
      auto &matrices = input.parsed_blocks.at(index);
      for(const auto &[i, j, value] : matrices.front())
        {
          F0.Set(i, j, value);
          if(i != j)
            F0.Set(j, i, value);
        }
      matrices.erase(matrices.begin());
      sdp_blocks_F.push_back(std::move(matrices));
    }
}

size_t SDP::primal_dimension() const
{
  return primal_objective_c.Height();
}

namespace
{
template <bool magnitudes>
Matrix sum_traces(const SDP &sdp, const Block_Diagonal_Matrix &Y)
{
  SDPB_ASSERT_EQUAL(sdp.sdp_blocks_F.size(), Y.blocks.size());
  Matrix traces(sdp.primal_dimension(), 1);
  // Workers own distinct components.
  parallel_for(sdp.primal_dimension(), [&](const size_t p) {
    BigFloat sum = 0;
    for(size_t b = 0; b < sdp.sdp_blocks_F.size(); ++b)
      {
        const auto &block = Y.blocks.at(b);
        for(const auto &[i, j, value] : sdp.sdp_blocks_F.at(b).at(p))
          {
            auto term = value * block.Get(i, j);
            if constexpr(magnitudes)
              term = Abs(term);
            sum += term;
            if(i != j)
              sum += term;
          }
      }
    traces.Set(p, 0, sum);
  });
  return traces;
}
}

// Local contributions only. The dual residual sums them over processes,
// whereas the Schur right hand side is summed by Q_Cholesky::solve.
Matrix SDP::local_traces(const Block_Diagonal_Matrix &Y) const
{
  return sum_traces<false>(*this, Y);
}

Matrix SDP::local_trace_magnitudes(const Block_Diagonal_Matrix &Y) const
{
  return sum_traces<true>(*this, Y);
}
}

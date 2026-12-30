#include "Loaded_SDP_Data.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"
#include "sdpb/sdp_solve/Block_Info/read_block_info.hxx"
#include "Solution_Data.hxx"
#include "launch.hxx"
#include "limit_resources.hxx"
#include "sdpb/sdp_solve/to_original_basis.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <algorithm>
#include <fstream>
#include <optional>

namespace Sdpb
{
namespace
{
// The place of an SDP's block among the blocks of this process, if it's there
std::optional<size_t> find_local(const Block_Info &block_info, size_t index)
{
  const auto &indices = block_info.block_indices;
  const auto it = std::find(indices.begin(), indices.end(), index);
  if(it == indices.end())
    return std::nullopt;
  return static_cast<size_t>(it - indices.begin());
}

bool is_constant(const Problem_Record::Block &block)
{
  return block.num_points == 1;
}

std::string labels_of_constant_blocks(const Problem_Record &problem)
{
  std::string result;
  for(const auto &block : problem.blocks)
    if(is_constant(block) && !block.label.empty())
      result += (result.empty() ? "" : ", ") + block.label;
  return result.empty() ? "none" : result;
}
}

Loaded_SDP::Loaded_SDP(const Environment &env,
                       const std::filesystem::path &path,
                       const SDPB_Parameters &parameters)
{
  check_precision(parameters.solver.precision);
  check_num_threads(env);
  const auto thread_limit = limit_resources(env, parameters.solver.max_memory);
  Timers timers(env, parameters.verbosity);
  auto blocks = Block_Info::create(env, path, parameters.verbosity);
  rethrow_on_all_processes("Reading the SDP", [&] {
    SDP sdp(path, blocks, timers);
    if(auto &basis = sdp.working_basis; basis && mpi::Rank() == 0)
      {
        Scoped_Timer timer(timers, "read_basis_rows");
        auto matrix = basis->open_matrix();
        basis->cached_matrix = read_basis_rows(
          matrix, basis->original_normalization.values.size());
      }
    data = std::make_unique<Data>(
      Data{path, gmp::Precision(), std::move(blocks), std::move(sdp), {}});
  });
}

Loaded_SDP::~Loaded_SDP() = default;

Loaded_SDP::Constant_Block
Loaded_SDP::constant_block(const std::string &label) const
{
  const auto &problem = data->sdp.problem;
  SDPB_ASSERT(problem.has_value(), data->sdp_path,
              " has no labels of matrices: an older pmp2sdp wrote it");
  const auto &blocks = problem->blocks;
  std::optional<size_t> found;
  for(size_t i = 0; i < blocks.size(); ++i)
    {
      if(label.empty() || blocks[i].label != label)
        continue;
      SDPB_ASSERT(!found.has_value(), "Matrices ", found.value_or(0), " and ",
                  i, " of ", data->sdp_path, " both have the label '", label,
                  "'");
      found = i;
    }
  SDPB_ASSERT(found.has_value(), "No matrix of ", data->sdp_path,
              " has the label '", label,
              "'. Matrices of constants with a label: ",
              labels_of_constant_blocks(*problem));
  const size_t index = found.value();
  const auto &block = blocks[index];
  SDPB_ASSERT(is_constant(block), "The matrix '", label,
              "' isn't constant. Matrices of constants with a label: ",
              labels_of_constant_blocks(*problem));
  // The row multiplier in c and B is sampleScalings, not the
  // reducedSampleScalings used for the bilinear basis.
  BigFloat weight;
  rethrow_on_all_processes("Reading the constant block's sample weight", [&] {
    if(mpi::Rank() != 0)
      return;
    const auto info = read_sdp_json(data->sdp_path, "pmp_info.json");
    SDPB_ASSERT(info.IsArray() && index < info.Size(),
                "No sample data for block ", index);
    const auto &entry = info[static_cast<rapidjson::SizeType>(index)];
    SDPB_ASSERT(entry.IsObject() && entry.HasMember("index")
                  && entry["index"].IsUint64()
                  && entry["index"].GetUint64() == index
                  && entry.HasMember("sampleScalings"),
                "Invalid sample data for block ", index);
    const auto &weights = entry["sampleScalings"];
    SDPB_ASSERT(weights.IsArray() && weights.Size() == 1
                  && weights[0].IsString(),
                "Expected one sample weight for block ", index);
    const std::string text(weights[0].GetString());
    SDPB_ASSERT(text.size() == weights[0].GetStringLength(),
                "Invalid sample weight");
    weight = BigFloat(text);
    SDPB_ASSERT(weight.Sign() > 0,
                "Expected a positive sample weight for block ", index);
  });
  mpi::Broadcast(weight, 0);
  return {index, block.dim, weight};
}

Loaded_SDP::Row_Scale Loaded_SDP::combine_rows(const Constant_Block &block,
                                               const Matrix &coefficients)
{
  SDPB_ASSERT_EQUAL(data->precision, gmp::Precision());
  const auto index = find_local(data->block_info, block.index);
  // 0 on the other processes: the sum below is the owner's
  int64_t scale_log2 = 0;
  rethrow_on_all_processes("Combining rows", [&] {
    if(!index.has_value())
      return;
    auto &c = data->sdp.primal_objective_c.blocks.at(*index);
    auto &B = data->sdp.free_var_matrix.blocks.at(*index);
    const auto [given, is_new]
      = data->given_rows.try_emplace(block.index, Block_Rows{c, B});
    auto combined = Sdpb::combine_rows(given->second, coefficients);
    c = std::move(combined.rows.c);
    B = std::move(combined.rows.B);
    scale_log2 = combined.scale_log2;
  });
  return {mpi::AllReduce(scale_log2, mpi::SUM)};
}

Loaded_SDP::Constant_Block_Values
Loaded_SDP::values(const Constant_Block &block, const Solution &solution) const
{
  const auto index = find_local(data->block_info, block.index);
  const int64_t num_rows = block.dim * (block.dim + 1) / 2;
  Constant_Block_Values result{Matrix(num_rows, 1), Matrix(num_rows, 1)};
  rethrow_on_all_processes("Computing c - B y", [&] {
    if(!index.has_value())
      return;
    const auto &sdp = data->sdp;
    const auto given = data->given_rows.find(block.index);
    const bool is_given = given != data->given_rows.end();
    result.c_minus_By = c_minus_By(
      is_given ? given->second.c : sdp.primal_objective_c.blocks.at(*index),
      is_given ? given->second.B : sdp.free_var_matrix.blocks.at(*index),
      solution.data().state.y);
    const auto &X = solution.X(*index, 0);
    SDPB_ASSERT_EQUAL(size_t(X.Width()), block.dim);
    for_each_pair(block.dim, [&](int64_t r, int64_t s) {
      result.X.Set(pair_index(r, s), 0, X.Get(r, s));
    });
    // The solver's X is q^2 times that of the header, for a basis (q)
    const auto q = sdp.bilinear_bases.at(2 * *index).Get(0, 0);
    result.X *= BigFloat(1) / (q * q);
  });
  const int owner
    = mpi::AllReduce(index.has_value() ? mpi::Rank() : -1, mpi::MAX);
  Broadcast(result.c_minus_By, owner, mpi::COMM_WORLD);
  Broadcast(result.X, owner, mpi::COMM_WORLD);
  return result;
}
}

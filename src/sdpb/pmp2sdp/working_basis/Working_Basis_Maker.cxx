#include "Working_Basis_Maker.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "gram_term.hxx"
#include "../Dual_Constraint_Group/component_sample.hxx"
#include "../Dual_Constraint_Group/compute_initial_scale_log2.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/Byte_Buffer.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/gather_bytes.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <utility>

namespace Sdpb
{
namespace
{
// Decimal digits of the entries of T. They set how close T^T G T is to 1, and
// not the accuracy of the SDP: any T gives the same program.
constexpr int basis_digits = 120;

class Stopwatch
{
public:
  [[nodiscard]] double seconds() const
  {
    return std::chrono::duration<double>(clock::now() - start).count();
  }

private:
  using clock = std::chrono::steady_clock;
  clock::time_point start = clock::now();
};

// H (see the header)
Matrix bilinear_gram(const Dual_Constraint_Group &group)
{
  const size_t n = group.num_points;
  Matrix H(n, n);
  Zero(H);
  for(const auto &basis : group.bilinear_bases)
    {
      if(basis.Height() == 0 || basis.Width() == 0)
        continue;
      SDPB_ASSERT_EQUAL(basis.Width(), n,
                        SDPB_DEBUG_STRING(group.block_index));
      Matrix V(basis.Height(), n);
      for(size_t j = 0; j < n; ++j)
        for(size_t i = 0; i < basis.Height(); ++i)
          V.Set(i, j, basis(i, j));
      Matrix VtV(n, n);
      Syrk(V, VtV);
      for(size_t j = 0; j < n; ++j)
        for(size_t i = 0; i <= j; ++i)
          {
            const auto x = VtV.Get(i, j);
            const auto h = H.Get(i, j) + x * x;
            H.Set(i, j, h);
            H.Set(j, i, h);
          }
    }
  return H;
}

bool is_zero(const Dual_Constraint_Group &group, const size_t pair,
             const size_t n)
{
  const auto *samples
    = n == 0 ? &group.constraint_constants.at(pair * group.num_points)
             : group.constraint_matrix.segment(pair, n - 1);
  return samples == nullptr
         || std::all_of(samples, samples + group.num_points,
                        [](const BigFloat &x) { return x.Sign() == 0; });
}

// log10 sum_i |T_ij| sqrt(G_ii)
double expected_digits_lost(const Working_Basis::Column &column,
                            const std::vector<double> &log2_G)
{
  double largest = -std::numeric_limits<double>::infinity();
  for(const auto &[i, t] : column)
    largest = std::max(largest, log2_abs(t) + log2_G[i] / 2);
  double sum = 0;
  for(const auto &[i, t] : column)
    sum += std::exp2(log2_abs(t) + log2_G[i] / 2 - largest);
  return (largest + std::log2(sum)) * std::log10(2.0);
}

// One owner holds the entire diagonal block. The lower factor's inverse
// is the transpose of the required change of basis. Only rank zero writes
// it, so send the nonzeros there, one block at a time.
Byte_Writer factor_block(const std::vector<size_t> &indices, const Matrix &G)
{
  Byte_Writer columns;
  const Cholesky_Factor factor(G, Cholesky_Factor::Prepare::step_length);
  const auto &inverse = factor.get_L_inverse();
  for(size_t j = 0; j < indices.size(); ++j)
    {
      columns.put(log2_abs(G.Get(j, j)));
      Working_Basis::Column column;
      for(size_t i = 0; i <= j; ++i)
        if(const auto x = inverse.Get(j, i); x.Sign() != 0)
          column.emplace_back(indices[i], x);
      columns.put(column.size());
      for(const auto &[i, x] : column)
        {
          columns.put(i);
          columns.put(x);
        }
    }
  return columns;
}

void read_columns(Working_Basis &basis, std::vector<double> &log2_G,
                  const std::vector<size_t> &indices, Byte_Reader reader)
{
  for(const auto j : indices)
    {
      log2_G[j] = reader.get<double>();
      const auto count = reader.get<size_t>();
      auto &column = basis.columns[j];
      column.reserve(count);
      for(size_t k = 0; k < count; ++k)
        {
          const auto i = reader.get<size_t>();
          column.emplace_back(i, reader.get<BigFloat>());
        }
    }
  SDPB_ASSERT(reader.at_end());
}

// A block lives on just one process. Sum its pairs with the same nonzero
// components together, then add those sums in block order. Grouping by
// process instead would change the rounding when blocks move between ranks.
using Block_Support = std::pair<size_t, std::vector<size_t>>;
using Local_Terms = std::map<Block_Support, std::vector<size_t>>;

std::map<Block_Support, int> contributors(const Local_Terms &local)
{
  Byte_Writer writer;
  for(const auto &[key, terms] : local)
    {
      writer.put(key.first);
      writer.put(key.second);
      writer.put(mpi::Rank());
    }
  const auto bytes = all_gather_bytes(writer.bytes(), mpi::COMM_WORLD);
  std::map<Block_Support, int> ranks;
  for(Byte_Reader reader(bytes); !reader.at_end();)
    {
      const auto block = reader.get<size_t>();
      auto support = reader.get<std::vector<size_t>>();
      const auto rank = reader.get<int>();
      const auto inserted
        = ranks.emplace(Block_Support{block, std::move(support)}, rank);
      SDPB_ASSERT(inserted.second, "Duplicate contribution from block ",
                  block);
    }
  return ranks;
}
}

Working_Basis_Maker::Working_Basis_Maker(const size_t num_components)
    : num_components(num_components), entries(num_components)
{}

void Working_Basis_Maker::add(const Dual_Constraint_Group &group)
{
  SDPB_ASSERT_EQUAL(group.constraint_matrix.Width() + 1, num_components);
  if(group.num_points < 2)
    {
      ++num_degree_0_blocks;
      return;
    }
  const Stopwatch time;
  std::shared_ptr<const Cholesky_Factor> factor;
  for_each_pair(group.dim, [&](const size_t r, const size_t s) {
    const size_t index = pair_index(r, s);
    Pair pair;
    for(size_t n = 0; n < num_components; ++n)
      if(!is_zero(group, index, n))
        {
          pair.components.push_back(n);
          entries[n].push_back(to_block_entry(group.block_index, index));
        }
    if(!pair.components.empty())
      {
        if(!factor)
          factor = std::make_shared<Cholesky_Factor>(
            bilinear_gram(group), Cholesky_Factor::Prepare::step_length);
        pair.block_index = group.block_index;
        pair.is_diagonal = r == s;
        pair.factor = factor;
        pair.P = Matrix(group.num_points, pair.components.size());
        for(size_t a = 0; a < pair.components.size(); ++a)
          for(size_t k = 0; k < group.num_points; ++k)
            pair.P.Set(k, a,
                       component_sample(group, index, pair.components[a], k));
        pairs.push_back(std::move(pair));
      }
  });
  seconds_add += time.seconds();
}

std::vector<Matrix>
Working_Basis_Maker::make_gram(const std::vector<std::vector<size_t>> &blocks,
                               const std::vector<int64_t> &initial_scale_log2)
{
  std::vector<size_t> block_of(num_components), position(num_components);
  std::vector<Matrix> gram(blocks.size());
  for(size_t b = 0; b < blocks.size(); ++b)
    {
      const auto &indices = blocks[b];
      for(size_t j = 0; j < indices.size(); ++j)
        {
          block_of[indices[j]] = b;
          position[indices[j]] = j;
        }
      if(static_cast<int>(b % mpi::Size()) == mpi::Rank())
        {
          gram[b] = Matrix(indices.size(), indices.size());
          Zero(gram[b]);
        }
    }

  Local_Terms local;
  for(size_t k = 0; k < pairs.size(); ++k)
    local[{pairs[k].block_index, pairs[k].components}].push_back(k);
  for(const auto &[key, sender] : contributors(local))
    {
      const auto &support = key.second;
      const size_t b = block_of[support.front()];
      const int owner = b % mpi::Size();
      if(mpi::Rank() != sender && mpi::Rank() != owner)
        continue;
      for(const auto i : support)
        SDPB_ASSERT_EQUAL(block_of[i], b);
      Matrix sum;
      if(sender == mpi::Rank())
        {
          sum = Matrix(support.size(), support.size());
          Zero(sum);
          for(const auto k : local.at(key))
            {
              auto pair = std::move(pairs[k]);
              BigFloat weight(pair.is_diagonal ? 1 : 2);
              if(!initial_scale_log2.empty())
                multiply_by_power_of_2(
                  weight.gmp_float,
                  2 * initial_scale_log2.at(pair.block_index));
              add_gram_term(*pair.factor, weight, pair.P, sum);
            }
        }
      add_contribution(sender, owner, support, position, sum, gram[b]);
    }
  pairs.clear();
  return gram;
}

// The components' entries in all ranks' blocks
std::vector<std::vector<Block_Entry>> Working_Basis_Maker::all_entries() const
{
  Byte_Writer writer;
  writer.put(entries);
  const auto bytes = all_gather_bytes(writer.bytes(), mpi::COMM_WORLD);

  std::vector<std::vector<Block_Entry>> result(num_components);
  for(Byte_Reader reader(bytes); !reader.at_end();)
    {
      const auto rank_units
        = reader.get<std::vector<std::vector<Block_Entry>>>();
      for(size_t n = 0; n < num_components; ++n)
        result[n].insert(result[n].end(), rank_units[n].begin(),
                         rank_units[n].end());
    }
  for(size_t n = 0; n < num_components; ++n)
    {
      SDPB_ASSERT(!result[n].empty(), "--workingBasisPrecision: component ", n,
                  " of the functional is zero in every block of positive "
                  "degree, so that there is no working basis");
      std::sort(result[n].begin(), result[n].end());
    }
  return result;
}

Working_Basis_Report
Working_Basis_Maker::make(const std::filesystem::path &output_file,
                          const std::vector<int64_t> &initial_scale_log2,
                          const Verbosity verbosity)
{
  Working_Basis_Report report;
  report.num_degree_0_blocks
    = mpi::AllReduce(num_degree_0_blocks, mpi::SUM, mpi::COMM_WORLD);
  const Stopwatch gram_time;
  const auto classes = make_component_classes(all_entries());
  report.num_classes = classes.size();
  for(const auto &c : classes)
    report.largest_class = std::max(report.largest_class, c.components.size());
  if(mpi::Rank() == 0 && verbosity >= Verbosity::debug)
    {
      std::ostringstream os;
      for(const auto &c : classes)
        os << " " << c.components.size() << "/" << c.entries.size();
      Output("Working basis: classes (components/pairs of a block):",
             os.str());
    }

  const auto blocks = gram_blocks(classes, num_components);
  auto gram = make_gram(blocks, initial_scale_log2);
  report.seconds_gram
    = mpi::AllReduce(seconds_add + gram_time.seconds(), mpi::MAX);
  const Stopwatch basis_time;
  std::vector<Byte_Writer> columns(blocks.size());
  for(size_t b = mpi::Rank(); b < blocks.size(); b += mpi::Size())
    {
      columns[b] = factor_block(blocks[b], gram[b]);
      gram[b] = Matrix();
    }
  report.seconds_cholesky = mpi::AllReduce(basis_time.seconds(), mpi::MAX);
  Working_Basis basis;
  basis.columns.resize(num_components);
  std::vector<double> log2_G(num_components);
  for(size_t b = 0; b < blocks.size(); ++b)
    {
      const auto bytes = gather_bytes(columns[b].bytes(), mpi::COMM_WORLD);
      if(mpi::Rank() == 0)
        read_columns(basis, log2_G, blocks[b], Byte_Reader(bytes));
    }
  report.seconds_basis = basis_time.seconds();

  if(mpi::Rank() == 0)
    {
      std::vector<double> digits_lost;
      for(const auto &column : basis.columns)
        {
          SDPB_ASSERT(!column.empty());
          digits_lost.push_back(expected_digits_lost(column, log2_G));
        }
      std::sort(digits_lost.begin(), digits_lost.end());
      report.expected_digits_lost = digits_lost.back();
      report.median_digits_lost = digits_lost[digits_lost.size() / 2];
      report.num_entries = basis.num_entries();

      basis.expected_digits_lost = report.expected_digits_lost;
      const auto significant_bits
        = static_cast<long>(basis_digits * std::log2(10.0)) + 1;
      write_working_basis(output_file, basis, significant_bits);
    }
  mpi::Broadcast(report.num_entries, 0, mpi::COMM_WORLD);
  mpi::Broadcast(report.expected_digits_lost, 0, mpi::COMM_WORLD);
  mpi::Broadcast(report.median_digits_lost, 0, mpi::COMM_WORLD);
  return report;
}
}

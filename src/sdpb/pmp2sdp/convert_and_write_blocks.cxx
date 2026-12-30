#include "sdpb/sdpb_util/BuildString.hxx"
#include "convert_and_write_blocks.hxx"

#include "Dual_Constraint_Group/compute_initial_scale_log2.hxx"
#include "Output_SDP/convert_blocks.hxx"
#include "SDP_Block_Writer.hxx"
#include "apply_encoding_points.hxx"
#include "working_basis/Basis_Change.hxx"
#include "truncate_precision.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace Sdpb
{
namespace
{
// How the scale of a block of degree 0 is chosen
enum class Degree_0_Rule
{
  // It stays as it is in the input
  keep,
  // By the median of the other blocks (Encoding_Scale)
  median,
  // By its own term in SDPB's matrix Q (degree_0_term_log2())
  own_term
};

Degree_0_Rule degree_0_rule(const Pmp2sdp_Parameters &parameters)
{
  if(!parameters.has_encoding_points())
    return Degree_0_Rule::keep;
  if(parameters.has_working_basis())
    return Degree_0_Rule::own_term;
  // The points and scalings of a file are made for an iterate of SDPB, which
  // refers to the blocks of degree 0 as they are
  if(parameters.encoding_points == Encoding_Points_Rule::file)
    return Degree_0_Rule::keep;
  return Degree_0_Rule::median;
}

PVM_Info truncated_pvm_info(const Polynomial_Matrix_Program &pmp,
                            const size_t i, const mp_bitcnt_t precision)
{
  PVM_Info result(pmp.matrices.at(i), pmp.matrix_index_local_to_global.at(i),
                  pmp.block_paths.at(i));
  truncate_precision(result.sample_points, precision);
  if(result.encoding_scaling_factors.empty())
    {
      truncate_precision(result.sample_scalings, precision);
      truncate_precision(result.reduced_sample_scalings, precision);
    }
  // Keep the saved scalings at working precision for --workingBasisFrom.
  truncate_precision(result.encoding_scaling_factors, precision);
  return result;
}

// The exponents by which this rank's blocks of degree 0 were changed
struct Degree_0_Exponents
{
  size_t num_blocks = 0, num_scaled = 0;
  int64_t min = std::numeric_limits<int64_t>::max();
  int64_t max = std::numeric_limits<int64_t>::min();

  void add(const std::optional<int64_t> &exponent)
  {
    ++num_blocks;
    if(!exponent.has_value())
      return;
    min = std::min(min, exponent.value());
    max = std::max(max, exponent.value());
    if(exponent.value() != 0)
      ++num_scaled;
  }

  // Collective
  void print(const Verbosity verbosity) const
  {
    const auto &comm = mpi::COMM_WORLD;
    const auto all_blocks = mpi::AllReduce(num_blocks, mpi::SUM, comm);
    const auto all_scaled = mpi::AllReduce(num_scaled, mpi::SUM, comm);
    const auto all_min = mpi::AllReduce(min, mpi::MIN);
    const auto all_max = mpi::AllReduce(max, mpi::MAX);
    if(mpi::Rank() != 0 || verbosity < Verbosity::regular || all_min > all_max)
      return;
    Output("encodingPoints: ", all_scaled, " of ", all_blocks,
           " blocks of degree 0 multiplied by 2^e, e from ", all_min, " to ",
           all_max);
  }
};

// What is left of the blocks once they are written
struct Written_Blocks
{
  // Of this rank's blocks
  std::vector<PVM_Info> pvm_infos;
  // The rest only for an SDP written at encoding points, on every rank.
  // The exponent of each block's start (compute_initial_scale_log2.hxx)
  std::vector<int64_t> initial_scale_log2;
  // Decimal digits lost in the step to the encoding points: the largest
  // number for a block
  double encoding_digits_lost = 0;
  // If the blocks of degree 0 were scaled by the others' median
  std::optional<Encoding_Scale> encoding_scale;
};

// How many blocks need their polynomials solved for the normalization: only
// one polynomial of each vector is then stored in that form
// (Normalized_Polynomials.hxx)
void print_num_normalized_blocks(const Polynomial_Matrix_Program &pmp,
                                 const Pmp2sdp_Parameters &parameters,
                                 const size_t local)
{
  if(!is_nontrivial(pmp.normalization))
    return;
  const size_t num_blocks = mpi::AllReduce(local, mpi::SUM, mpi::COMM_WORLD);
  if(num_blocks > 0 && parameters.is_printing())
    Output("Memory: ", num_blocks, " of ", pmp.num_matrices,
           " blocks apply the normalization while they are sampled");
}

// Only a block scaled by the median has to wait for other blocks.
class Converted_Block_Writer
{
public:
  Converted_Block_Writer(Polynomial_Matrix_Program &pmp,
                         const Pmp2sdp_Parameters &parameters,
                         const Reused_SDP *reuse, SDP_Block_Writer &writer)
      : pmp(pmp),
        parameters(parameters),
        reuse(reuse),
        writer(writer),
        rule(degree_0_rule(parameters))
  {
    if(parameters.has_encoding_points())
      result.initial_scale_log2.assign(pmp.num_matrices, 0);
  }

  // The block made from pmp.matrices[i]
  void add(const size_t i, Dual_Constraint_Group &&group)
  {
    // The working basis leaves samples even for coefficient input.
    // Their rounding errors can grow in interpolation to the new points.
    if(pmp.matrices.at(i).is_sampled())
      parameters.check_pmp_precision(group.encoding_digits_lost,
                                     "the step to the encoding points");
    else
      ++num_polynomial_blocks;
    free_polynomials(pmp.matrices.at(i));
    if(!parameters.has_encoding_points())
      {
        write(i, group);
        return;
      }
    if(rule == Degree_0_Rule::median)
      {
        add_block_log2(group, encoded_log2, degree_0_log2);
        if(group.num_points == 1)
          {
            degree_0_blocks.emplace_back(i, std::move(group));
            return;
          }
      }
    write_encoded(i, group);
  }

  // After all blocks. Collective.
  Written_Blocks finish()
  {
    if(rule == Degree_0_Rule::median)
      {
        set_encoding_scale();
        for(auto &[i, group] : degree_0_blocks)
          write_encoded(i, group);
        degree_0_blocks.clear();
      }
    if(rule != Degree_0_Rule::keep)
      exponents.print(parameters.verbosity);
    if(parameters.has_encoding_points())
      {
        result.encoding_digits_lost = mpi::AllReduce(
          result.encoding_digits_lost, mpi::MAX, mpi::COMM_WORLD);
        result.initial_scale_log2
          = gather_initial_scale_log2(std::move(result.initial_scale_log2));
      }
    print_num_normalized_blocks(pmp, parameters, num_polynomial_blocks);
    return std::move(result);
  }

private:
  Polynomial_Matrix_Program &pmp;
  const Pmp2sdp_Parameters &parameters;
  const Reused_SDP *reuse;
  SDP_Block_Writer &writer;
  const Degree_0_Rule rule;
  Degree_0_Exponents exponents;

  // This rank's blocks of degree 0, with their indices in pmp.matrices
  std::vector<std::pair<size_t, Dual_Constraint_Group>> degree_0_blocks;
  // Of this rank's blocks
  Block_Log2 encoded_log2, degree_0_log2;
  Written_Blocks result;
  size_t num_polynomial_blocks = 0;

  static void free_polynomials(Polynomial_Vector_Matrix &m)
  {
    m.sampled_values.reset();
    for(size_t r = 0; r < m.polynomials.Height(); ++r)
      for(size_t c = 0; c < m.polynomials.Width(); ++c)
        Polynomial_Vector().swap(m.polynomials(r, c));
  }

  void write_encoded(const size_t i, Dual_Constraint_Group &group)
  {
    if(rule != Degree_0_Rule::keep && group.num_points == 1)
      {
        const auto exponent = degree_0_exponent(group);
        exponents.add(exponent);
        if(exponent.value_or(0) != 0)
          scale_degree_0_block(group, pmp.matrices.at(i), exponent.value());
      }
    result.initial_scale_log2.at(group.block_index)
      = compute_initial_scale_log2(group);
    result.encoding_digits_lost
      = std::max(result.encoding_digits_lost, group.encoding_digits_lost);
    write(i, group);
  }

  void write(const size_t i, const Dual_Constraint_Group &group)
  {
    result.pvm_infos.push_back(
      truncated_pvm_info(pmp, i, parameters.precision));
    writer.write_block(group);
  }

  void set_encoding_scale()
  {
    // The reused blocks count once: on rank 0
    if(reuse != nullptr && mpi::Rank() == 0)
      {
        const auto reused = reuse->reused_encoding_scale();
        encoded_log2.insert(encoded_log2.end(), reused.encoded.begin(),
                            reused.encoded.end());
        degree_0_log2.insert(degree_0_log2.end(), reused.degree_0.begin(),
                             reused.degree_0.end());
      }
    result.encoding_scale
      = gather_encoding_scale(encoded_log2, degree_0_log2, mpi::COMM_WORLD);
    if(reuse != nullptr)
      reuse->check_degree_0_exponents(result.encoding_scale.value());
  }

  // None for a zero block
  [[nodiscard]] std::optional<int64_t>
  degree_0_exponent(const Dual_Constraint_Group &group) const
  {
    if(rule == Degree_0_Rule::own_term)
      {
        const double term_log2 = degree_0_term_log2(group);
        // The term changes by 2^(2 e)
        return std::isfinite(term_log2)
                 ? std::optional<int64_t>(std::llround(-term_log2 / 2))
                 : std::nullopt;
      }
    const auto it
      = std::find_if(degree_0_log2.begin(), degree_0_log2.end(),
                     [&](const auto &index_and_value) {
                       return index_and_value.first == group.block_index;
                     });
    if(it == degree_0_log2.end())
      return std::nullopt;
    return result.encoding_scale->degree_0_exponent(it->second);
  }
};
}

void convert_and_write_blocks(Prepared_Output output,
                              Polynomial_Matrix_Program &pmp, Output_SDP &sdp,
                              const Pmp2sdp_Parameters &parameters,
                              const Reused_SDP *reuse,
                              Basis_Change *basis_change,
                              const size_t num_threads, Timers &timers,
                              const std::function<bool()> &read_more)
{
  SDP_Block_Writer writer(std::move(output), pmp.num_matrices,
                          parameters.output_format, parameters.zip,
                          parameters.precision, timers, reuse);
  const auto blocks = [&] {
    Converted_Block_Writer block_writer(pmp, parameters, reuse, writer);
    convert_blocks(
      pmp,
      is_nontrivial(pmp.normalization) ? &pmp.normalization.value() : nullptr,
      num_threads, timers,
      [&](const size_t i, Dual_Constraint_Group &&group) {
        block_writer.add(i, std::move(group));
      },
      read_more);
    return block_writer.finish();
  }();
  if(parameters.has_encoding_points())
    {
      check_encoding_digits_lost(blocks.encoding_digits_lost, parameters);
      sdp.encoding_scale = blocks.encoding_scale;
      set_initial_scale(sdp, blocks.initial_scale_log2, pmp, reuse,
                        basis_change, parameters);
    }

  Scoped_Timer write_timer(timers, "write_sdp");
  SDP_Block_Writer::Extra_Files extra_files;
  if(basis_change != nullptr)
    extra_files = [&](const std::filesystem::path &directory) {
      write_working_basis_files(directory, *basis_change);
    };
  writer.finish(sdp, blocks.pvm_infos, parameters.verbosity, extra_files);
  if(basis_change != nullptr)
    remove_temporary_files(*basis_change);
}
}

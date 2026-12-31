#include "sdpb/sdpb_util/BuildString.hxx"
#include "Basis_Change.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "change_basis.hxx"
#include "../Dual_Constraint_Group/compute_initial_scale_log2.hxx"
#include "../Dual_Constraint_Group/balance_encoding_scalings.hxx"
#include "../Output_SDP/convert_blocks.hxx"
#include "../Precision_Scope.hxx"
#include "../Reused_SDP.hxx"
#include "../apply_encoding_points.hxx"
#include "../output_paths.hxx"
#include "sdpb/matrix/resources.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/pmp/normalization_or_trivial.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <utility>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
// Collective over all ranks
void print(const Balanced_Scalings_Report &report, const double exponent)
{
  const auto num_blocks
    = mpi::AllReduce(report.num_blocks, mpi::SUM, mpi::COMM_WORLD);
  const double spread
    = mpi::AllReduce(report.max_spread_log10, mpi::MAX, mpi::COMM_WORLD);
  if(mpi::Rank() != 0)
    return;
  Output("Feasibility problem: changed the scalings of ", num_blocks,
         " blocks for SDPB's starting point, by up to 10^", spread * exponent,
         " (startMeasureExponent ", exponent,
         "; the largest entries of a block's rows span up to 10^", spread,
         ")");
  constexpr double max_safe_change = 20;
  if(spread * exponent > max_safe_change)
    SDPB_PRINT_WARNING("The scalings of a block are changed by more than 10^",
                       max_safe_change,
                       ": SDPB may need a higher precision for the first "
                       "iterations.");
}

void print(const Basis_Change &basis_change)
{
  if(const auto *given
     = std::get_if<Given_Working_Basis>(&basis_change.source))
    {
      Output("Working basis of ", given->sdp.string(), ", made with ",
             basis_change.Q_precision(), " bits");
      return;
    }
  const auto &r = std::get<Made_Working_Basis>(basis_change.source).report;
  Output("Working basis made with ", basis_change.Q_precision(),
         " bits: ", r.num_classes, " classes of components (largest ",
         r.largest_class, "), ", r.num_entries, " nonzero entries, ",
         r.num_degree_0_blocks,
         " blocks of degree 0 left out; expected cancellation ",
         r.expected_digits_lost, " decimal digits (median ",
         r.median_digits_lost, "); matrix Q ", r.seconds_gram, " s, basis ",
         r.seconds_basis, " s (Cholesky and inverse ", r.seconds_cholesky,
         " s)");
}

// Makes the working basis for the start that SDPB will have, and writes T to
// basis_file. Each block is converted without a normalization,
// used and freed.
Made_Working_Basis
make_working_basis(const fs::path &basis_file, Polynomial_Matrix_Program &pmp,
                   const Pmp2sdp_Parameters &parameters,
                   const size_t num_threads, Timers &timers)
{
  Made_Working_Basis basis{};
  basis.Q_precision
    = std::get<New_Working_Basis>(parameters.working_basis).Q_precision;
  // pmp2sdp has already set aside any constant objective.
  const bool is_feasibility
    = std::all_of(pmp.objective.begin(), pmp.objective.end(),
                  [](const BigFloat &x) { return x.Sign() == 0; });
  const double exponent = parameters.start_measure_exponent.value_or(0.5);
  const bool balance_scalings
    = is_feasibility && exponent > 0
      && parameters.encoding_points == Encoding_Points_Rule::poleQuadrature;

  Balanced_Scalings_Report scalings_report;
  std::vector<int64_t> initial_scale_log2(pmp.num_matrices, 0);
  Working_Basis_Maker maker(pmp.objective.size());
  convert_blocks(pmp, nullptr, num_threads, timers,
                 [&](const size_t i, Dual_Constraint_Group &&group) {
                   if(balance_scalings)
                     balance_encoding_scalings(group, pmp.matrices.at(i),
                                               pmp.normalization, exponent,
                                               scalings_report);
                   initial_scale_log2.at(group.block_index)
                     = compute_initial_scale_log2(group);
                   const Precision_Scope precision(basis.Q_precision);
                   maker.add(group);
                 });
  if(balance_scalings && parameters.verbosity >= Verbosity::regular)
    print(scalings_report, exponent);
  else if(mpi::Rank() == 0 && parameters.verbosity >= Verbosity::regular)
    Output("Kept the scalings of all blocks for SDPB's starting point (",
           !is_feasibility ? "the problem has an objective"
           : exponent == 0 ? "--startMeasureExponent 0"
                           : "no computed encoding scalings",
           ")");
  initial_scale_log2
    = gather_initial_scale_log2(std::move(initial_scale_log2));

  {
    const Precision_Scope precision(basis.Q_precision);
    // SDPB does not use these scales for a feasibility problem
    const auto used_initial_scale_log2
      = is_feasibility || !parameters.has_encoding_points()
          ? std::vector<int64_t>()
          : initial_scale_log2;
    basis.report
      = maker.make(basis_file, used_initial_scale_log2, parameters.verbosity);
  }
  if(parameters.has_encoding_points())
    basis.initial_scale_log2 = std::move(initial_scale_log2);
  return basis;
}

void take_given_basis(const fs::path &basis_file,
                      Polynomial_Matrix_Program &pmp,
                      const Given_Working_Basis &given_basis,
                      const Pmp2sdp_Parameters &parameters)
{
  if(mpi::Rank() == 0)
    {
      fs::copy_file(given_basis.basis_file, basis_file);
      if(!given_basis.matrix_hash.empty())
        SDPB_ASSERT(hash_of_file(basis_file) == given_basis.matrix_hash,
                    "Wrong working basis in ", given_basis.basis_file);
    }
  if(parameters.encoding_points != Encoding_Points_Rule::poleQuadrature)
    return;
  const auto report = take_encoding_scalings(pmp, given_basis.sdp);
  const auto num_changed
    = mpi::AllReduce(report.num_changed, mpi::SUM, mpi::COMM_WORLD);
  const auto num_other_points
    = mpi::AllReduce(report.num_other_points, mpi::SUM, mpi::COMM_WORLD);
  if(mpi::Rank() == 0 && parameters.verbosity >= Verbosity::regular
     && num_changed + num_other_points > 0)
    Output("workingBasisFrom: ", num_changed,
           " blocks take their encoding scalings from ",
           given_basis.sdp.string(), "; ", num_other_points,
           " blocks have other encoding points than there, and keep their "
           "own scalings");
}

// Both a cold start and --workingBasisFrom must use the same numbers, even in
// the last bits of a block. Round the measure through decimal once before
// converting. Leave 64 bits for the round trip through pmp_info.json.
// Both extra precisions are at least 64 bits, so this retains at least
// 64 bits beyond the output precision.
BigFloat saved_scaling(const BigFloat &value)
{
  std::ostringstream text;
  text.precision(std::ceil((gmp::Precision() - 64) * std::log10(2.0)));
  text << value;
  return BigFloat(text.str());
}

// new / old where they differ, for each block
void set_encoding_scaling_factors(
  Polynomial_Matrix_Program &pmp,
  const std::vector<std::vector<BigFloat>> &old_scalings)
{
  for(size_t i = 0; i < pmp.matrices.size(); ++i)
    {
      auto &m = pmp.matrices[i];
      const auto &old = old_scalings.at(i);
      if(m.encoding_scalings == old)
        continue;
      SDPB_ASSERT_EQUAL(m.encoding_scalings.size(), old.size());
      m.encoding_scaling_factors.clear();
      for(size_t k = 0; k < old.size(); ++k)
        {
          auto &scaling = m.encoding_scalings[k];
          scaling = saved_scaling(scaling);
          m.encoding_scaling_factors.push_back(scaling / old[k]);
        }
    }
}

// Q_cond_number, (max_k U_kk / min_k U_kk)^2 for Q = U^T U, that SDPB will
// print for its first iteration if T^T G T = 1 (Working_Basis_Maker.hxx), but
// for the blocks of degree 0. Then Q = 1 + v v^T with v_j = n_j / n_m, n the
// new normalization, n_m its largest element and j != m, and U_kk^2 = (1 +
// sum_(i<=k) v_i^2) / (1 + sum_(i<k) v_i^2).
double expected_Q_cond_number(const std::vector<BigFloat> &normalization)
{
  const size_t max_index = max_normalization_index(normalization);
  double sum = 1, smallest = std::numeric_limits<double>::infinity(),
         largest = 0;
  for(size_t j = 0; j < normalization.size(); ++j)
    {
      if(j == max_index)
        continue;
      const double v
        = static_cast<double>(normalization[j] / normalization[max_index]);
      const double ratio = (sum + v * v) / sum;
      sum += v * v;
      smallest = std::min(smallest, ratio);
      largest = std::max(largest, ratio);
    }
  return largest / smallest;
}

void check_digits_lost(const double digits_lost,
                       const double expected_digits_lost,
                       const Pmp2sdp_Parameters &parameters)
{
  const double bits_to_digits = std::log10(2.0);
  const double extra_digits
    = static_cast<double>(parameters.conversion_precision()
                          - parameters.precision)
      * bits_to_digits;
  constexpr int expected_bits_left = 64;
  SDPB_ASSERT(expected_digits_lost
                <= extra_digits - expected_bits_left * bits_to_digits,
              "The change to the working basis is expected to cancel ",
              expected_digits_lost,
              " decimal digits. Raise --workingBasisExtraPrecision, and "
              "give the input with as many digits.");
  constexpr double min_digits_to_compare = 1;
  if(mpi::Rank() == 0
     && std::holds_alternative<Working_Basis_Of_SDP>(parameters.working_basis)
     && expected_digits_lost >= min_digits_to_compare
     && digits_lost < expected_digits_lost / 2)
    SDPB_PRINT_WARNING(
      "The change to the working basis cancelled only ", digits_lost,
      " decimal digits of the expected ", expected_digits_lost,
      ". The working basis of --workingBasisFrom may belong to another "
      "program: compare Q_cond_number in SDPB's first "
      "iteration with the expected one.");
}
}

fs::path temporary_basis_directory(const fs::path &output_path)
{
  return path_beside(output_path, ".frame-work");
}

namespace
{
Basis_Change
prepare_basis(Polynomial_Matrix_Program &pmp,
              const Pmp2sdp_Parameters &parameters,
              const std::optional<Given_Working_Basis> &given_basis,
              const size_t num_threads, Timers &timers)
{
  const auto work_directory
    = temporary_basis_directory(parameters.output_path);
  const auto basis_file = work_directory / "basis.txt";
  if(mpi::Rank() == 0)
    {
      remove_output(work_directory);
      fs::create_directories(work_directory);
    }
  std::vector<std::vector<BigFloat>> old_scalings;
  for(const auto &m : pmp.matrices)
    old_scalings.push_back(m.encoding_scalings);
  Basis_Change basis_change;
  if(given_basis)
    {
      take_given_basis(basis_file, pmp, *given_basis, parameters);
      basis_change.source = *given_basis;
    }
  else
    basis_change.source
      = make_working_basis(basis_file, pmp, parameters, num_threads, timers);
  basis_change.basis_file = basis_file;
  basis_change.normalization_omitted = !pmp.normalization.has_value();
  basis_change.normalization
    = normalization_or_trivial(pmp.normalization, pmp.objective.size());
  basis_change.eliminated_component
    = max_normalization_index(basis_change.normalization);
  for(const auto &[path, count] : pmp.sources)
    basis_change.parts.push_back(path.filename().string());

  set_encoding_scaling_factors(pmp, old_scalings);
  // The basis file is complete
  mpi::Barrier(mpi::COMM_WORLD);

  return basis_change;
}

void apply_basis(Polynomial_Matrix_Program &pmp, Basis_Change &basis_change,
                 const Pmp2sdp_Parameters &parameters, const Reused_SDP *reuse,
                 Timers &timers)
{
  Scoped_Timer basis_timer(timers, "change_basis");
  const auto basis = read_working_basis(basis_change.basis_file);
  // --pmpPrecision describes the new input. A linked block was checked
  // when it was written, but still counts in the report for this SDP.
  parameters.check_pmp_precision(basis.expected_digits_lost,
                                 "the change of basis");
  // Matrix parts may be read by disjoint groups. A writer precision
  // is an upper limit on accuracy, even without --pmpPrecision.
  constexpr auto unknown = std::numeric_limits<int64_t>::max();
  const auto writer_bits = mpi::AllReduce(
    pmp.writer_precision.value_or(unknown), mpi::MIN, mpi::COMM_WORLD);
  const double bits_lost = basis.expected_digits_lost / std::log10(2.0);
  SDPB_ASSERT(
    writer_bits == unknown
      || static_cast<double>(writer_bits - parameters.precision) >= bits_lost,
    "Input writer precision of ", writer_bits, " bits minus an expected ",
    bits_lost, " bits lost leaves ", writer_bits - std::ceil(bits_lost),
    " bits for --precision=", parameters.precision,
    ". Raise the input precision to at least ",
    parameters.precision + std::ceil(bits_lost),
    " bits or lower --precision. Parts can be less accurate than their "
    "writer precision.");
  // The Gram matrix squares the condition number. Keep the five
  // decimal digits specified by --workingBasisPrecision.
  const double gram_bits
    = std::ceil((2 * basis.expected_digits_lost + 5) / std::log10(2.0));
  SDPB_ASSERT(static_cast<double>(basis_change.Q_precision()) >= gram_bits,
              "Expected loss of ", basis.expected_digits_lost,
              " decimal digits needs at least ", gram_bits,
              " bits for the Gram matrix, given ", basis_change.Q_precision(),
              ". Rebuild with a higher --workingBasisPrecision.");
  // All ranks have the same objective and normalization.
  auto digits_lost = change_basis(pmp, basis, parameters);
  basis_change.block_digits_lost = std::move(digits_lost.blocks);
  SDPB_ASSERT(!basis_change.block_digits_lost.empty()
              && basis_change.block_digits_lost.size()
                   <= std::numeric_limits<int>::max());
  mpi::AllReduce(basis_change.block_digits_lost.data(),
                 static_cast<int>(basis_change.block_digits_lost.size()),
                 mpi::MAX, mpi::COMM_WORLD);
  basis_change.digits_lost
    = *std::max_element(basis_change.block_digits_lost.begin(),
                        basis_change.block_digits_lost.end());
  if(reuse != nullptr)
    reuse->complete_basis_change(basis_change);
  if(mpi::Rank() == 0 && parameters.verbosity >= Verbosity::regular)
    {
      print(basis_change);
      Output("Working basis: estimated cancellation ",
             basis_change.digits_lost, " decimal digits in the blocks, ",
             digits_lost.vectors,
             " in the objective or normalization; Q_cond_number in SDPB's "
             "first iteration should be about 10^",
             std::log10(expected_Q_cond_number(pmp.normalization.value())),
             ", without the blocks of degree 0");
    }
  check_digits_lost(basis_change.digits_lost, basis.expected_digits_lost,
                    parameters);
}
}

Basis_Change
change_to_working_basis(Polynomial_Matrix_Program &pmp,
                        const Pmp2sdp_Parameters &parameters,
                        const std::optional<Given_Working_Basis> &given_basis,
                        const Reused_SDP *reuse, const size_t num_threads,
                        Timers &timers)
{
  Scoped_Timer timer(timers, "working_basis");

  auto basis_change
    = prepare_basis(pmp, parameters, given_basis, num_threads, timers);
  // The Gram matrices are no longer needed once the basis is written.
  if(!given_basis)
    release_unused_matrix_memory();
  apply_basis(pmp, basis_change, parameters, reuse, timers);
  return basis_change;
}

void remove_temporary_files(const Basis_Change &basis_change)
{
  mpi::Barrier(mpi::COMM_WORLD);
  if(mpi::Rank() == 0)
    fs::remove_all(basis_change.basis_file.parent_path());
}
}

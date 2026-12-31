#pragma once

#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/pmp/Polynomial.hxx"
#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"
#include "sdpb/sdpb_util/Simple_Matrix.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace Sdpb
{
// One block (polynomial vector matrix) of a PMP: an element of
// PositiveMatrixWithPrefactorArray in the JSON format, see (3.1) in the SDPB
// Manual and docs/json_schema/pmp_schema.json. Only polynomials, or in its
// place sampled_values, is required.
// When adding numerical data, also update use_conversion_precision() in
// read_polynomial_matrix_program.cxx for sources made at lower precision.
struct PMP_Block
{
  // A label for the constraint, for example its symmetry sector. Several can
  // have the same. Empty: no label
  std::string label;
  // Symmetric matrix of vectors of N+1 polynomials (the objective's length)
  Simple_Matrix<Polynomial_Vector> polynomials;
  // In place of polynomials: their values at the sample points, for a
  // source that can evaluate them faster than it can find their
  // coefficients. Goes with sample_points or num_sample_points (one of
  // them), and with the prefactor if there is more than one point.
  std::optional<Simple_Matrix<Sampled_Vector>> sampled_values;
  // The number of sample points, if they are the default ones of the
  // reduced prefactor
  std::optional<int64_t> num_sample_points;
  // Default: e^-x (1 if the polynomials are constants)
  std::optional<Damped_Rational> prefactor;
  // Default: prefactor
  std::optional<Damped_Rational> reduced_prefactor;
  // Keep at most this many poles in the reduced prefactor, the rightmost
  // ones (default or negative: all). pmp2sdp's --maxNumPoles also applies,
  // to all blocks: the lower limit counts.
  std::optional<int64_t> max_num_poles;
  // By default, the rest is computed from the prefactors.
  // num_points = 1 + the polynomials' maximum degree - the number of poles
  // of prefactor + the number of poles kept in the reduced prefactor;
  // the points and both scalings have num_points elements.
  std::optional<std::vector<BigFloat>> sample_points;
  std::optional<std::vector<BigFloat>> sample_scalings;
  std::optional<std::vector<BigFloat>> reduced_sample_scalings;
  // Two bases: q_0, q_1, ... with q_m of degree m, at least num_points/2 of
  // them in the second one and (num_points+1)/2 in the first (rounded down)
  std::optional<std::array<Polynomial_Vector, 2>> bilinear_basis;
  // Absent for the half-line. On a closed interval the default prefactor
  // is one, including for sampled values.
  std::optional<Closed_Interval> interval;
};

// What a source gives on one rank. See (3.1) in the SDPB Manual.
// At least one source of a PMP gives the objective. It may give it on any
// or all ranks of its group; the same holds for the normalization. The
// sources that give the objective (or the normalization) give the same
// vector, and the objective, the normalization and each block's vectors of
// polynomials have the same length.
struct PMP_Read_Result
{
  // If recorded by the writer, an upper limit on the accuracy in bits.
  std::optional<int64_t> writer_precision;
  // Vector a_0..a_N, if the source has it
  std::optional<std::vector<BigFloat>> objective;
  // Normalization vector n_0..n_N, if the source has it
  std::optional<std::vector<BigFloat>> normalization;
  // Number of blocks of the source, the same on every rank of the group
  // (the reader checks this)
  size_t num_blocks = 0;
  // All the blocks that this rank owns (PMP_Source::owns) and no
  // others, by their index in the source, 0 <= index < num_blocks
  // (the reader checks this)
  std::map<size_t, PMP_Block> blocks;

  PMP_Read_Result() = default;

  // Allow moving and prevent accidental copying
  PMP_Read_Result(const PMP_Read_Result &other) = delete;
  PMP_Read_Result(PMP_Read_Result &&other) noexcept = default;
  PMP_Read_Result &operator=(const PMP_Read_Result &other) = delete;
  PMP_Read_Result &operator=(PMP_Read_Result &&other) noexcept = default;
};

// One input of a polynomial matrix program: a file, or blocks made in
// memory. read_polynomial_matrix_program() gives each source to a group
// of ranks by its cost; the source's blocks are spread over that group.
// The reader keeps each group on one node, since reading a file from
// several nodes may be slower: to use several nodes, split the blocks into
// several sources.
//
// An exception from cost() or read() is thrown on some ranks only, while
// the others wait in a collective: a program that gets an exception from
// read_polynomial_matrix_program() or pmp2sdp() ends with MPI_Abort, as
// the pmp2sdp program does.
class PMP_Source
{
public:
  PMP_Source() = default;
  virtual ~PMP_Source() = default;

  // Prevent copying through the base class, which would leave out the
  // derived class's data
  PMP_Source(const PMP_Source &other) = delete;
  PMP_Source(PMP_Source &&other) = delete;
  PMP_Source &operator=(const PMP_Source &other) = delete;
  PMP_Source &operator=(PMP_Source &&other) = delete;

  // The rank of comm that returns block block_index of a source
  // (0 <= block_index < its number of blocks): round-robin, from rank 0.
  // A source may build a block on several ranks of comm and send it to
  // that rank.
  [[nodiscard]] static int
  owner(const mpi::Comm &comm, const size_t block_index)
  {
    return static_cast<int>(block_index % static_cast<size_t>(comm.Size()));
  }

  // Whether this rank returns that block
  [[nodiscard]] static bool
  owns(const mpi::Comm &comm, const size_t block_index)
  {
    return owner(comm, block_index) == comm.Rank();
  }

  // Names the source's content (not empty). It is written as its blocks'
  // "path" in pmp_info.json (spectrum reads it), and sources with equal
  // names must have equal blocks, so that an SDP's blocks can be found
  // again by the name of their input.
  [[nodiscard]] virtual std::string name() const = 0;

  // Relative work of read(), in any unit: only the ratios between the
  // sources of one run matter. The file sources give their size in bytes,
  // so a program that mixes its own sources with them chooses costs on
  // that scale. The sum of all costs, times the number of ranks, must fit
  // in size_t (the reader checks this). Called on one rank only.
  [[nodiscard]] virtual size_t cost() const = 0;

  // For a source whose ranks make their blocks independently:
  //   PMP_Read_Result result;
  //   result.objective = ...;
  //   result.num_blocks = num_blocks;
  //   for(size_t i = 0; i < num_blocks; ++i)
  //     if(owns(comm, i))
  //       result.blocks.emplace(i, make_block(i)); // a PMP_Block
  //   return result;
  // Collective over comm, the communicator of the source's group (the
  // ranks that read it). comm is valid only during the call.
  // Returns the source's number of blocks (the same on every rank of the
  // group) and all the blocks this rank owns, and the objective and
  // normalization if the source has them (one rank of the group is
  // enough). Throws on bad input.
  virtual PMP_Read_Result read(const mpi::Comm &comm) = 0;

  // The number of blocks of a source that has neither objective nor
  // normalization and knows this number without reading its input; the
  // default is for all other sources. The reader reads the sources that
  // answer here after the others: by then no rank waits for another group,
  // so each group goes on to its own work as soon as it has read them.
  [[nodiscard]] virtual std::optional<size_t> num_blocks_if_known() const
  {
    return std::nullopt;
  }

  // The objective, the normalization and the number of blocks, without the
  // blocks. Called on one rank only, for a source whose blocks are not
  // wanted. A source overrides this if it can do so faster than by making
  // the blocks.
  virtual PMP_Read_Result read_without_blocks()
  {
    auto result = read(mpi::COMM_SELF);
    result.blocks.clear();
    return result;
  }
};

// A source for a path of the input list (made absolute and normalized by
// std::filesystem::weakly_canonical), or nullptr if the path is not of the
// program's own format.
using PMP_Source_Factory = std::function<std::unique_ptr<PMP_Source>(
  const std::filesystem::path &path)>;

// The sources of an input list: each .nsv file is replaced by the files it
// lists (recursively), and each file is offered to factory first, then
// read as JSON (.json), CBOR (.cbor), Mathematica (.m) or XML (.xml).
// Rank 0 calls on_list for each NSV path, including nested lists.
// Collective over all ranks, which give the same files and factory.
// Throws for a file of another extension that factory doesn't take.
std::vector<std::unique_ptr<PMP_Source>> pmp_sources_from_files(
  const std::vector<std::filesystem::path> &input_files,
  const PMP_Source_Factory &factory = {},
  const std::function<void(const std::filesystem::path &)> &on_list = {});
}

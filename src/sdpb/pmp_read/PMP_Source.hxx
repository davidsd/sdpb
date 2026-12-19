#pragma once

#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"

#include <El.hpp>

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
// Tells a PMP_Source which ranks read it and which of them returns which
// block. Valid only during PMP_Source::read().
struct PMP_Read_Context
{
  // The ranks that read the source, all on one node. Every rank of the
  // group calls read() on the same sources, in the same order.
  // A source whose ranks work independently doesn't need it.
  const El::mpi::Comm &group;
  // Maximum number of poles kept in a reduced prefactor (-1: all).
  // A source applies it: it passes it to the Polynomial_Vector_Matrix
  // constructor (max_num_poles_opt) of each block it makes. The reader
  // checks this.
  int64_t max_num_poles;

  // Whether this rank returns block i of the source
  // (0 <= i < its number of blocks)
  [[nodiscard]] bool owns(const size_t block_index) const
  {
    return owner(block_index) == group.Rank();
  }

  // The rank of group that returns block i: round-robin, from rank 0. A
  // source may build a block on several ranks of the group and send it to
  // that rank.
  [[nodiscard]] int owner(const size_t block_index) const
  {
    return static_cast<int>(block_index % static_cast<size_t>(group.Size()));
  }
};

// What a source gives on one rank. See (3.1) in the SDPB Manual.
// At least one source of a PMP gives the objective. It may give it on any
// or all ranks of its group; the same holds for the normalization. The
// sources that give the objective (or the normalization) give the same
// vector, and the objective, the normalization and each block's vectors of
// polynomials have the same length.
struct PMP_Read_Result
{
  // Vector a_0..a_N, if the source has it
  std::optional<std::vector<El::BigFloat>> objective;
  // Normalization vector n_0..n_N, if the source has it
  std::optional<std::vector<El::BigFloat>> normalization;
  // Number of blocks (polynomial vector matrices) of the source,
  // the same on every rank of the group (the reader checks this)
  size_t num_matrices = 0;
  // All the blocks that this rank owns (PMP_Read_Context::owns) and no
  // others, by their index in the source, 0 <= index < num_matrices
  // (the reader checks this)
  std::map<size_t, Polynomial_Vector_Matrix> parsed_matrices;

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
// The group is on one node: to use several nodes, split the blocks into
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
  //   result.num_matrices = num_blocks;
  //   for(size_t i = 0; i < num_blocks; ++i)
  //     if(context.owns(i))
  //       result.parsed_matrices.emplace(i, make_block(i));
  //   return result;
  // Collective over context.group: every rank of the group calls it.
  // Returns the source's number of blocks (the same on every rank of the
  // group) and all the blocks this rank owns, and the objective and
  // normalization if the source has them (one rank of the group is
  // enough). Throws on bad input.
  virtual PMP_Read_Result read(const PMP_Read_Context &context) = 0;
};

// A source for a path of the input list (made absolute and normalized by
// std::filesystem::weakly_canonical), or nullptr if the path is not of the
// program's own format.
using PMP_Source_Factory = std::function<std::unique_ptr<PMP_Source>(
  const std::filesystem::path &path)>;

// The sources of an input list: each .nsv file is replaced by the files it
// lists (recursively), and each file is offered to factory first, then
// read as JSON (.json), Mathematica (.m) or XML (.xml).
// Throws for a file of another extension that factory doesn't take.
std::vector<std::unique_ptr<PMP_Source>>
pmp_sources_from_files(const std::vector<std::filesystem::path> &input_files,
                       const PMP_Source_Factory &factory = {});
}

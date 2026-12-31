#pragma once

#include "Polynomial_Vector_Matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace Sdpb
{
// Result of JSON/Mathematica/xml input parsing.
// Format is described in SDPB Manual, eq. (3.1)
// NB: SDPB internals use format (2.2), which doesn't have normalization vector.
// Conversion from (3.1) to (2.2)
// takes place in pmp2sdp/Dual_Constraint_Group constructor,
// before writing to sdp directory
struct Polynomial_Matrix_Program
{
  // vector a_i, i=0..N
  std::vector<BigFloat> objective;
  // normalization vector n_i, i=0..N
  std::optional<std::vector<BigFloat>> normalization;
  // Least precision recorded by the sources read on this rank.
  std::optional<int64_t> writer_precision;
  void include_writer_precision(const std::optional<int64_t> bits)
  {
    if(bits && (!writer_precision || bits < writer_precision))
      writer_precision = bits;
  }
  // Total number of matrices
  size_t num_matrices = 0;
  // In case of several processes,
  // each process owns only some matrices.
  std::vector<Polynomial_Vector_Matrix> matrices;
  // global index of matrices[i], lies in [0..num_matrices)
  std::vector<size_t> matrix_index_local_to_global;
  // input path for each of the matrices
  std::vector<std::filesystem::path> block_paths;
  // Name and number of matrices of each input, in the order of the matrices
  std::vector<std::pair<std::filesystem::path, size_t>> sources;
  // The ranks that read the same input as this one, which may help each
  // other to convert its matrices; a null communicator if this rank is alone
  std::shared_ptr<MPI_Comm_Wrapper> group_comm;
  // The matrices of the group: global index and owner's rank in group_comm,
  // in the order of the indices
  std::vector<std::pair<size_t, int>> group_matrices;

  Polynomial_Matrix_Program(std::vector<BigFloat> objective,
                            std::optional<std::vector<BigFloat>> normalization,
                            size_t num_matrices,
                            std::vector<Polynomial_Vector_Matrix> matrices,
                            std::vector<size_t> matrix_index_local_to_global,
                            std::vector<std::filesystem::path> block_paths)
      : objective(std::move(objective)),
        normalization(std::move(normalization)),
        num_matrices(num_matrices),
        matrices(std::move(matrices)),
        matrix_index_local_to_global(std::move(matrix_index_local_to_global)),
        block_paths(std::move(block_paths))
  {
    // Validate
    SDPB_ASSERT(this->num_matrices != 0);
    SDPB_ASSERT(!this->objective.empty());
    if(this->normalization.has_value())
      SDPB_ASSERT_EQUAL(this->objective.size(), this->normalization->size());
    SDPB_ASSERT(this->matrices.size() <= num_matrices,
           SDPB_DEBUG_STRING(this->matrices.size()), SDPB_DEBUG_STRING(num_matrices));
    SDPB_ASSERT_EQUAL(this->matrices.size(),
                 this->matrix_index_local_to_global.size());
    SDPB_ASSERT_EQUAL(this->matrices.size(), this->block_paths.size());

    for(const size_t global_index : this->matrix_index_local_to_global)
      {
        SDPB_ASSERT(global_index < num_matrices, SDPB_DEBUG_STRING(global_index),
               SDPB_DEBUG_STRING(num_matrices));
      }
    // TODO: we should also check that matrix indices from all ranks
    // are unique and cover [0, num_matrices) range.
    // read_polynomial_matrix_program() checks this for the PMPs it reads.
  }

  // Allow move and prohibit copy

  Polynomial_Matrix_Program(const Polynomial_Matrix_Program &other) = delete;
  Polynomial_Matrix_Program(Polynomial_Matrix_Program &&other) noexcept
    = default;
  Polynomial_Matrix_Program &operator=(const Polynomial_Matrix_Program &other)
    = delete;
  Polynomial_Matrix_Program &
  operator=(Polynomial_Matrix_Program &&other) noexcept
    = default;
};
}

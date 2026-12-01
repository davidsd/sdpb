#pragma once

#include "pmp/Polynomial_Vector_Matrix.hxx"

#include <El.hpp>

#include <filesystem>
#include <optional>
#include <vector>

struct PMP_File_Parse_Result
{
  // Vector a_0..a_N, see (3.1) in SDPB Manual
  std::optional<std::vector<El::BigFloat>> objective;
  // Normaliation vector n_0..n_N, see (3.1) in SDPB Manual
  std::optional<std::vector<El::BigFloat>> normalization;
  // Total number of PMWP matrices in file
  size_t num_matrices = 0;
  // If file is read by several processes,
  // each process saves only some matrices, according to should_parse_matrix()
  // parsed_matrices is a map: index -> matrix,
  // where 0 <= index < num_matrices
  std::map<size_t, Polynomial_Vector_Matrix> parsed_matrices;

  PMP_File_Parse_Result() = default;

  static void validate(const PMP_File_Parse_Result &result);

  static PMP_File_Parse_Result
  read(const std::filesystem::path &input_path, int64_t max_num_poles,
       bool should_parse_objective, bool should_parse_normalization,
       const std::function<bool(size_t matrix_index)> &should_parse_matrix,
       // the ranks that read this file together (read_polynomial_matrix_program's group).
       // An assembled part (a .bind3.json binding) is built by all of them, each its share of the derivatives; the other formats ignore it.
       // Every rank of comm must call read() on the same file.
       const El::mpi::Comm &comm = El::mpi::COMM_SELF);

  // Allow moving and prevent accidential copying

  PMP_File_Parse_Result(const PMP_File_Parse_Result &other) = delete;
  PMP_File_Parse_Result(PMP_File_Parse_Result &&other) noexcept = default;
  PMP_File_Parse_Result &
  operator=(const PMP_File_Parse_Result &other) = delete;
  PMP_File_Parse_Result &
  operator=(PMP_File_Parse_Result &&other) noexcept = default;
};

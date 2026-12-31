#pragma once
#include "PMP_Source.hxx"
#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace Sdpb
{
// Reads the PMP from its sources; every rank gets the objective and
// normalization, and the matrices it owns (see PMP_Source).
// Collective over all ranks, which give the same sources in the same order.
//
// num_blocks_if_reused(name): the number of blocks of the source of that
// name if the caller has them already; nothing if not.
// Such blocks count in num_matrices and in the blocks' numbering, but no
// rank gets them. The source is read, without its blocks, only if the others
// lack the objective or the normalization.
Polynomial_Matrix_Program read_polynomial_matrix_program(
  const Environment &env,
  const std::vector<std::unique_ptr<PMP_Source>> &sources,
  int64_t max_num_poles, const Verbosity &verbosity, Timers &timers,
  const std::function<std::optional<size_t>(const std::string &source_name)>
    &num_blocks_if_reused
  = {});

// Both file overloads are for consumers of coefficients on the half-line.
// For sampled values or intervals, pass pmp_sources_from_files(input_files)
// to the overload above and use the corresponding representation.
Polynomial_Matrix_Program read_polynomial_matrix_program(
  const Environment &env,
  const std::vector<std::filesystem::path> &input_files, int64_t max_num_poles,
  const Verbosity &verbosity, Timers &timers);

Polynomial_Matrix_Program
read_polynomial_matrix_program(const Environment &env,
                               const std::filesystem::path &input_file,
                               int64_t max_num_poles,
                               const Verbosity &verbosity, Timers &timers);

// The files listed in an .nsv file (null-separated; relative paths are
// relative to the .nsv file's directory)
std::vector<std::filesystem::path>
read_nsv_file_list(const std::filesystem::path &input_file);

// The input files with each .nsv file replaced by the files it lists,
// recursively, each made weakly_canonical
std::vector<std::filesystem::path>
collect_files_expanding_nsv(const std::filesystem::path &input_file);

std::vector<std::filesystem::path> collect_files_expanding_nsv(
  const std::vector<std::filesystem::path> &input_files);
}

#pragma once

#include "pmp_read.hxx"

namespace Sdpb
{
// The sources and timers must outlive the reader. Construction agrees on
// counts, vectors and ownership collectively. A source that cannot give
// its count up front stays in results until its turn in the input order.
class PMP_Reader
{
  const std::vector<std::unique_ptr<PMP_Source>> &sources;
  const int64_t max_num_poles;
  const Verbosity verbosity;
  Timers &timers;
  std::map<size_t, PMP_Read_Result> results;
  std::vector<size_t> source_indices, offsets;
  size_t next = 0;

  PMP_Read_Result read(size_t index, const mpi::Comm &comm);
  Polynomial_Matrix_Program read_header(
    const Environment &env,
    const std::function<std::optional<size_t>(const std::string &)> &reused);

public:
  Polynomial_Matrix_Program program;

  PMP_Reader(
    const Environment &env,
    const std::vector<std::unique_ptr<PMP_Source>> &sources,
    int64_t max_num_poles, Verbosity verbosity, Timers &timers,
    const std::function<std::optional<size_t>(const std::string &)> &reused);

  // Append the next source to program, or return false at the end.
  // Collective within the group, even on ranks with no local matrix.
  bool read_next();
  void read_all();
};
}

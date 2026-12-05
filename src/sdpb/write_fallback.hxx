#pragma once
// A precision fallback request's record in <checkpointDir>/fallback, written
// by the file route (solve.hxx) and by a resident solve
// (resident/Resident.cxx), so that sdpb_fallback climbs the same way from either.

#include "SDPB_Parameters.hxx"
#include "sdp_solve/precision_fallback.hxx"
#include "sdp_solve/sdp_solve.hxx"
#include "sdpa_solve/sdpa_solve.hxx"

#include <El.hpp>
#include <filesystem>
#include <fstream>
#include <string>

namespace precision_fallback
{
  // As write_matrix, with every digit: gmpxx's operator<< honours the stream's precision, and an ofstream's default is 6.
  template <class T>
  void write_matrix_full(const El::Matrix<T> &matrix, std::ostream &stream,
                         const std::filesystem::path &path)
  {
    // every digit GMP holds: an mpf at "B bits" keeps whole limbs and more (448 -> 512 bits), so B log10 2 digits would
    // truncate it, and a reload would be a perturbation, not the same iterate
    const double held = double(std::max<mp_bitcnt_t>(El::BigFloat(1).Precision(), El::gmp::Precision())) + 64;
    stream.precision(int(std::ceil(held * std::log10(2.0))) + 3);
    El::Print(matrix,
              std::to_string(matrix.Height()) + " "
                + std::to_string(matrix.Width()),
              "\n", stream);
    stream << "\n";
    ASSERT(stream.good(), "Error when writing to: ", path);
  }

  template <class T>
  void write_matrix_full(const El::Matrix<T> &matrix,
                         const std::filesystem::path &path)
  {
    std::ofstream stream(path);
    write_matrix_full(matrix, stream, path);
  }

  template <class T>
  void write_distmatrix_full(const El::AbstractDistMatrix<T> &A,
                             const std::filesystem::path &path)
  {
    if(A.ColStride() == 1 && A.RowStride() == 1)
      {
        if(A.CrossRank() == A.Root() && A.RedundantRank() == 0)
          write_matrix_full(A.LockedMatrix(), path);
      }
    else
      {
        El::DistMatrix<T, El::CIRC, El::CIRC> A_CIRC_CIRC(A);
        if(A_CIRC_CIRC.CrossRank() == A_CIRC_CIRC.Root())
          write_matrix_full(A_CIRC_CIRC.LockedMatrix(), path);
      }
  }

  template <class XVec, class YVec, class PairedMatrix>
  void dump_iterate(const size_t iteration,
                    const std::vector<size_t> &block_indices, const XVec &x,
                    const PairedMatrix &X, const YVec &y,
                    const PairedMatrix &Y, const std::filesystem::path &dir)
  {
    namespace fs = std::filesystem;
    if(El::mpi::Rank() == 0)
      fs::create_directories(dir);
    El::mpi::Barrier(El::mpi::COMM_WORLD);
    for(size_t b = 0; b < x.blocks.size(); ++b)
      write_distmatrix_full(
        x.blocks[b],
        dir / ("x_" + std::to_string(block_indices.at(b)) + ".txt"));
    const auto &y_dist = y.blocks.at(0);
    if(y_dist.Root() == 0)
      {
        El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> y_circ(y_dist);
        if(El::mpi::Rank() == 0)
          write_matrix_full(y_circ.Matrix(), dir / "y.txt");
      }
    for(size_t b = 0; b < X.blocks.size(); ++b)
      {
        if(X.blocks[b].Height() == 0)
          continue;
        const auto index = 2 * block_indices.at(b / 2) + b % 2;
        write_distmatrix_full(
          X.blocks[b], dir / ("X_matrix_" + std::to_string(index) + ".txt"));
        write_distmatrix_full(
          Y.blocks[b], dir / ("Y_matrix_" + std::to_string(index) + ".txt"));
      }
    El::mpi::Barrier(El::mpi::COMM_WORLD);
    if(El::mpi::Rank() == 0)
      std::ofstream(dir / "DONE") << iteration << "\n";
  }
}

// A precision fallback request (sdp_solve/precision_fallback.hxx): the
// iterate at the start of the failing row, every digit, as a text checkpoint,
// and the one-line reason, in <checkpointDir>/fallback
inline void write_fallback(const SDPB_Parameters &parameters,
                           const Block_Info &block_info,
                           const SDP_Solver &solver, Timers &timers)
{
  namespace fs = std::filesystem;
  Scoped_Timer fallback_timer(timers, "write_fallback");
  const fs::path dir = precision_fallback::dir().empty()
                         ? parameters.solver.checkpoint_out / "fallback"
                         : precision_fallback::dir();
  const fs::path iterate = dir / "iterate";
  if(El::mpi::Rank() == 0)
    {
      fs::create_directories(dir);
      fs::remove(dir / "fallback.json");
      fs::remove_all(iterate);
    }
  El::mpi::Barrier(El::mpi::COMM_WORLD);
  const auto &r = precision_fallback::request();
  precision_fallback::dump_iterate(size_t(r.row), block_info.block_indices,
                                   solver.x, solver.X, solver.y, solver.Y,
                                   iterate);
  if(El::mpi::Rank() == 0)
    {
      const std::string line = precision_fallback::reason_line(
        r, El::gmp::Precision(), iterate, true);
      {
        std::ofstream out(dir / "fallback.json.tmp");
        out << line << "\n";
        out.close();
        ASSERT(out.good(), "Error when writing to: ", dir / "fallback.json");
      }
      fs::rename(dir / "fallback.json.tmp", dir / "fallback.json");
      El::Output("Precision fallback requested: ", line);
    }
  El::mpi::Barrier(El::mpi::COMM_WORLD);
}
inline void write_fallback(const SDPB_Parameters &,
                           const Sdpb::Sdpa::Block_Info &,
                           const Sdpb::Sdpa::SDP_Solver &, Timers &)
{
  // SDPA input: its solver has no fallback path (its Cholesky failures
  // abort as before), so no request is ever made
}

#pragma once

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"

#include <El.hpp>
#include <filesystem>

namespace Sdpb
{
template <class T>
void write_matrix(const El::Matrix<T> &matrix,
                  const std::filesystem::path &path)
{
  if(path.has_parent_path())
    make_directories(path.parent_path());
  std::ofstream stream(path);
  El::Print(matrix,
            std::to_string(matrix.Height()) + " "
              + std::to_string(matrix.Width()),
            "\n", stream);
  stream << "\n";
  SDPB_ASSERT(stream.good(), "Error when writing to: ", path);
}

// Collective: one rank gathers the matrix and writes the file.
template <class T>
void write_distmatrix(const El::AbstractDistMatrix<T> &matrix,
                      const std::filesystem::path &path)
{
  // Avoid a copy
  if(matrix.Grid().Size() == 1)
    {
      write_matrix(matrix.LockedMatrix(), path);
      return;
    }
  const El::DistMatrix<T, El::CIRC, El::CIRC> root_matrix(matrix);
  if(root_matrix.CrossRank() == root_matrix.Root())
    write_matrix(root_matrix.LockedMatrix(), path);
}
}

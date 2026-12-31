#pragma once

namespace Sdpb
{
// The vectors of a matrix that enter the dot products of a matrix product:
// rows of A and columns of B in A B, rows of both in A B^T
enum class Residues_Of
{
  rows,
  columns
};
}

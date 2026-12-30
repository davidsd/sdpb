#pragma once

#include "Working_Basis.hxx"
#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"

namespace Sdpb
{
struct Pmp2sdp_Parameters;

// Estimated cancellation in decimal digits
struct Digits_Lost
{
  // Maximum over entries, components and sample points, including
  // polynomial evaluation. Global block indices, zero for other ranks.
  std::vector<double> blocks;
  // In the new objective and normalization
  double vectors = 0;
};

// Writes the program in the basis: p' = T^T p, n' = T^T n, a' = T^T a
[[nodiscard]] Digits_Lost
change_basis(Polynomial_Matrix_Program &pmp, const Working_Basis &basis,
             const Pmp2sdp_Parameters &parameters);
}

#pragma once

#include "SDP/SDP_Working_Basis.hxx"
#include "sdpb/matrix/Matrix.hxx"

namespace Sdpb
{
// y in the basis of pmp2sdp's input, if the SDP is written in another one,
// with the input's normalization. Together they determine the functional z.
struct Original_Functional
{
  // Decimals with all the digits of `precision` (in bits)
  std::vector<std::string> y;
  // The input's normalization, and the component that y leaves out
  SDP_Normalization normalization;
  mp_bitcnt_t precision;
};

// Takes the decimals of y, as they are printed for the SDP, to the original
// basis. normalization: of the SDP, so in the working basis.
Original_Functional
to_original_basis(const SDP_Working_Basis &working_basis, const Matrix &y,
                  const SDP_Normalization &normalization);

// For repeated solves, parse once. Columns must match the normalization.
SDP_Working_Basis::Rows read_basis_rows(std::istream &basis, size_t size);
std::vector<Boost_Float>
apply_working_basis(const SDP_Working_Basis::Rows &rows,
                    const std::vector<std::string> &y,
                    const SDP_Normalization &working, mp_bitcnt_t bits);

// The basis file stores columns of T, with entries as integers times
// powers of two. Restore the normalized component of y,
// then apply T without keeping the matrix in memory.
std::vector<Boost_Float>
apply_working_basis(std::istream &basis, const std::vector<std::string> &y,
                    const SDP_Normalization &working, mp_bitcnt_t bits);
}

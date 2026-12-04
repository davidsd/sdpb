#pragma once

#include "sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.hxx"

class Block_Info;

void compute_schur_complement(
  const Block_Info &block_info, const Fixed_Width_Bilinear::Pairings &A_X_inv,
  const Fixed_Width_Bilinear::Pairings &A_Y, const El::Grid &grid,
  const Fixed_Width_Bilinear::Schur_Sink &emit, Timers &timers);

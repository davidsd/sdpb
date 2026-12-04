#pragma once

#include "sdp_solve/Block_Matrix/Flat_Block_Matrix.hxx"
#include "sdp_solve/Block_Matrix/Flat_Matrix_Workspace.hxx"
#include "sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.hxx"
#include "sdpb_util/Verbosity.hxx"

class BigInt_Shared_Memory_Syrk_Context;
class Block_Info;
struct Environment;
class Q_Grids;
struct SDP;

void initialize_schur_complement_solver(
  const Environment &env, const Block_Info &block_info, const SDP &sdp,
  const Fixed_Width_Bilinear::Pairings &A_X_inv,
  const Fixed_Width_Bilinear::Pairings &A_Y, const El::Grid &block_grid,
  Flat_Block_Matrix &schur_complement_cholesky,
  Flat_Block_Matrix &schur_off_diagonal,
  BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context, Flat_Block &Q,
  Timers &timers, El::Matrix<int32_t> &block_timings_ms,
  bool multimodular_trsm, int64_t multimodular_cholesky_Q, Verbosity verbosity,
  const Q_Grids *q_grids, int cholesky_Q_node_mode,
  Flat_Matrix_Workspace &workspace);

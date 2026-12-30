#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
// Each error is the maximal absolute value of its residues.
// These functions are collective.

void compute_dual_residues_and_error(const Block_Info &block_info,
                                     const SDP &sdp, const Matrix &y,
                                     const Paired_Block_Diagonal_Matrix &A_Y,
                                     Block_Vector &dual_residues,
                                     BigFloat &dual_error, Timers &timers);

void compute_primal_residues_and_error_P_Ax_X(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &x,
  const Paired_Block_Diagonal_Matrix &X,
  Paired_Block_Diagonal_Matrix &primal_residues, BigFloat &primal_error_P,
  Timers &timers);

// The residue is the sum of primal_residue_p over all processes
void compute_primal_residues_and_error_p_b_Bx(const Block_Info &block_info,
                                              const SDP &sdp,
                                              const Block_Vector &x,
                                              Matrix &primal_residue_p,
                                              BigFloat &primal_error_p);

// The functions above form products by residues, whose rounding error is
// relative to the largest entries of a row and a column. If these entries are
// never multiplied by each other, then that error can hide a term of the sum.
// The functions "by terms" below are slower: they add up the terms of each sum
// over sample points or over the rows of a basis, one by one. The error is
// relative to the largest term. Products with B are always computed this way.

// Subtract Tr(A_p Y) from each entry p of residues.
void subtract_traces_by_terms(const Block_Info &block_info,
                              const std::vector<Matrix> &bilinear_bases,
                              const Paired_Block_Diagonal_Matrix &Y,
                              Block_Vector &residues);

// dual_residues = c - Tr(A Y) - B y
void compute_dual_residues_by_terms(const Block_Info &block_info,
                                    const SDP &sdp, const Matrix &y,
                                    const Paired_Block_Diagonal_Matrix &Y,
                                    Block_Vector &dual_residues);

// primal_residues = sum_p A_p x[p] - X
// X and primal_residues must be different matrices.
void compute_primal_residues_by_terms(
  const Block_Info &block_info, const std::vector<Matrix> &bilinear_bases,
  const Block_Vector &x, const Paired_Block_Diagonal_Matrix &X,
  Paired_Block_Diagonal_Matrix &primal_residues);

// Both of the above, and their errors, at the point (x, X, y, Y)
void compute_residues_and_errors_by_terms(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &x,
  const Paired_Block_Diagonal_Matrix &X, const Matrix &y,
  const Paired_Block_Diagonal_Matrix &Y,
  Paired_Block_Diagonal_Matrix &primal_residues, BigFloat &primal_error_P,
  Block_Vector &dual_residues, BigFloat &dual_error, Timers &timers);
}

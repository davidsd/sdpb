#pragma once

// Precision-aware feasibility thresholds (--errorFloorFactor K).
//
// SDPB's primal and dual errors are absolute: max|P| with P = sum_p A_p x_p - X,
// max|p| with p = b - B^T x, and max|d| with d = c - Tr(A_* Y) - B y. Each is a
// sum of terms that cancel, so at a working precision of `prec` bits it cannot
// be computed below about 2^-prec times the size of those terms:
//
//   scale_P = max ( |X| + sum_p |x_p| |A_p| )            (entrywise)
//   scale_p = max_n ( |b_n| + sum_p |B_pn| |x_p| )
//   scale_D = max_p ( |c_p| + |Tr(A_p Y)| + sum_n |B_pn| |y_n| )
//
// (|Tr(A_p Y)| is taken term by term, as SDPB sums it.) With K > 0 a residue
// counts as feasible when it is below max(threshold, K * 2^-prec * scale):
// at the arithmetic's floor the iterate is feasible to working precision, and
// a smaller fixed threshold can be unattainable. K = 0 uses only the fixed
// thresholds. The default factor for each call is described below. Compute a scale
// only when its error is not already below the threshold.

#include "sdp_solve/Solver_Parameters.hxx"

#include <El.hpp>

#include <algorithm>

// The factor K a call of SDP_Solver::run uses. sdpb's
// default (not given) is for objective calls only: 0 when b = 0 (a
// feasibility call). An explicit value applies
// to every call. b's entries live on the ranks of its grid holding column 0;
// the OR is over that grid, so this is collective over b's grid. The callers
// that write checkpoint.json record this value, not the parameter.
inline El::BigFloat
call_error_floor_factor(const Solver_Parameters &parameters,
                        const El::DistMatrix<El::BigFloat> &b)
{
  if(!parameters.error_floor_factor_objective_only
     || parameters.error_floor_factor == El::BigFloat(0))
    return parameters.error_floor_factor;
  int nonzero = 0;
  for(int64_t row = 0; row < b.LocalHeight() && nonzero == 0; ++row)
    for(int64_t col = 0; col < b.LocalWidth(); ++col)
      if(b.GetLocal(row, col) != El::BigFloat(0))
        {
          nonzero = 1;
          break;
        }
  nonzero = El::mpi::AllReduce(nonzero, El::mpi::MAX, b.Grid().Comm());
  return nonzero != 0 ? parameters.error_floor_factor : El::BigFloat(0);
}

inline El::BigFloat
error_floor_threshold(const El::BigFloat &threshold, const El::BigFloat &factor,
                      const El::BigFloat &scale, const mp_bitcnt_t precision)
{
  if(!(factor > El::BigFloat(0)))
    return threshold;
  El::BigFloat floor = factor * El::Abs(scale);
  mpf_div_2exp(floor.gmp_float.get_mpf_t(), floor.gmp_float.get_mpf_t(),
               precision);
  return std::max(threshold, floor);
}

// Per-residue effective thresholds and the feasibility they imply.
struct Error_Floor_Thresholds
{
  El::BigFloat P, p, D;
};

inline Error_Floor_Thresholds
error_floor_thresholds(const El::BigFloat &primal_error_threshold,
                       const El::BigFloat &dual_error_threshold,
                       const El::BigFloat &factor, const El::BigFloat &scale_P,
                       const El::BigFloat &scale_p, const El::BigFloat &scale_D,
                       const mp_bitcnt_t precision)
{
  return {error_floor_threshold(primal_error_threshold, factor, scale_P,
                                precision),
          error_floor_threshold(primal_error_threshold, factor, scale_p,
                                precision),
          error_floor_threshold(dual_error_threshold, factor, scale_D,
                                precision)};
}

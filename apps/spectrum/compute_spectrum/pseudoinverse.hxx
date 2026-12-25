// Mostly copied from Elemental, src/lapack_like/funcs/Pseudoinverse.cpp,
// which is under the BSD 2-Clause License:
//
// Copyright (c) 2009-2016, Jack Poulson
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions
// are met:
//
// 1. Redistributions of source code must retain the above copyright
//    notice, this list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright
//    notice, this list of conditions and the following disclaimer in
//    the documentation and/or other materials provided with the
//    distribution.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
// FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
// COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
// INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
// BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
// LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
// CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
// LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
// ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

#pragma once

#include <El.hpp>

namespace Sdpb
{
// El::Pseudoinverse with more iterations. The number of iterations
// is not exposed in the API for El::Pseudoinverse, but is exposed in El::SVD.
inline El::Matrix<El::BigFloat> pseudoinverse(El::Matrix<El::BigFloat> A)
{
  const El::Int m = A.Height();
  const El::Int n = A.Width();
  const El::BigFloat eps = El::limits::Epsilon<El::BigFloat>();

  // Get the SVD
  El::Matrix<El::BigFloat> s;
  El::Matrix<El::BigFloat> U, V;
  El::SVDCtrl<El::BigFloat> ctrl;
  ctrl.overwrite = true;
  ctrl.bidiagSVDCtrl.approach = El::COMPACT_SVD;
  ctrl.bidiagSVDCtrl.tolType = El::RELATIVE_TO_MAX_SING_VAL_TOL;
  ctrl.bidiagSVDCtrl.tol = El::Max(m, n) * eps;
  // The default only does 6 iterations per value.  We need far more
  // because of high precision.
  ctrl.bidiagSVDCtrl.qrCtrl.maxIterPerVal = 100;
  El::SVD(A, U, s, V, ctrl);

  // Scale U with the inverted (nonzero) singular values, U := U / Sigma
  El::DiagonalSolve(El::RIGHT, El::NORMAL, s, U);

  // Form pinvA = (U Sigma V^H)^H = V (U Sigma)^H
  El::Matrix<El::BigFloat> result;
  El::Gemm(El::NORMAL, El::ADJOINT, El::BigFloat(1), V, U, result);
  return result;
}
}

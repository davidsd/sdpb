#pragma once

#include "sdpb/matrix/Matrix.hxx"

#include <stdexcept>
#include <string>

namespace Sdpb
{
// The vectors center + sum_k u_k axis_k with sum_k u_k^2 <= 1, which are the
// OPE coefficients lambda of one request. The columns are the axes, then zeros
// if there are fewer than n - 1 of them, then the center.
struct Ellipsoid
{
  Matrix columns;
};

// What is wrong with a line that isn't a request
struct Request_Error : std::runtime_error
{
  using std::runtime_error::runtime_error;
};

// {"center": ["1", "3/7"], "axes": [["1/100", "0"]]}, all of length n.
// "axes" can be left out. Throws Request_Error.
Ellipsoid read_ellipsoid(const std::string &line, int64_t n);

// For a symmetric n x n matrix M and q(lambda) = lambda^T M lambda, the program
// asks for
//
//   q(center + sum_k u_k axis_k) >= (1 - sum_k u_k^2) q(center) / 2
//
// for all real u_k. Inside the ellipsoid this gives q >= 0. It is the same as
//
//   R = V + V_nn J / 2 >= 0,  V = columns^T M columns,  J = diag(1,...,1,-1).
//
// For a single vector R is q(center)/2 times the identity.
//
// The rows and columns of the result are the pairs r <= s in the order (0,0),
// (0,1), (1,1), (0,2), ...: R_p = sum_q coefficients(p, q) M_q.
Matrix region_coefficients(const Ellipsoid &ellipsoid);

// The matrix P with tr(P M) = tr(X R) for each M. X: the entries for the pairs.
Matrix dual_matrix(const Ellipsoid &ellipsoid, const Matrix &X);
}

#pragma once

#include "assert.hxx"

#include <iostream>
#include <string>

namespace Sdpb
{
// pmp2sdp --encodingPoints: the points at which the SDP is written
// (pmp/encoding_points.hxx)
enum class Encoding_Points_Rule
{
  samplePoints,
  // pole_quadrature_encoding_points()
  poleQuadrature,
  // The points and scalings of --encodingPointsFile
  file
};

inline std::istream &operator>>(std::istream &in, Encoding_Points_Rule &rule)
{
  std::string token;
  in >> token;
  if(token == "samplePoints")
    rule = Encoding_Points_Rule::samplePoints;
  else if(token == "poleQuadrature")
    rule = Encoding_Points_Rule::poleQuadrature;
  else if(token == "file")
    rule = Encoding_Points_Rule::file;
  else
    in.setstate(std::ios_base::failbit);
  return in;
}

inline std::ostream &
operator<<(std::ostream &out, const Encoding_Points_Rule &rule)
{
  switch(rule)
    {
    case Encoding_Points_Rule::samplePoints: return out << "samplePoints";
    case Encoding_Points_Rule::poleQuadrature: return out << "poleQuadrature";
    case Encoding_Points_Rule::file: return out << "file";
    }
  SDPB_LOGIC_ERROR("Unknown Encoding_Points_Rule: ", static_cast<int>(rule));
}
}

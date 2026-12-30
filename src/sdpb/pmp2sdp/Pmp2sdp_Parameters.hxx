#pragma once

#include "Block_File_Format.hxx"
#include "sdpb/sdpb_util/Encoding_Points_Rule.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <boost/program_options.hpp>

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace Sdpb
{
// Two ways to get a working basis (working_basis/Working_Basis.hxx):
// one made for the program, with this many bits
struct New_Working_Basis
{
  int64_t Q_precision;
};
// that of another SDP. If Q_precision is given, that basis must have been made
// with as many bits.
struct Working_Basis_Of_SDP
{
  std::filesystem::path sdp;
  std::optional<int64_t> Q_precision;
};

// Parameters of pmp2sdp() for any program that converts PMP sources to an SDP
struct Pmp2sdp_Parameters
{
  // The precision in bits. The program sets it with
  // Environment::set_precision() before it makes its sources;
  // pmp2sdp() checks that it is the current one.
  int precision = 0;
  // The SDP directory (or zip file) to write
  std::filesystem::path output_path;
  // Maximum number of poles in a reduced prefactor (-1: all)
  int64_t max_num_poles = -1;
  Block_File_Format output_format = Block_File_Format::bin;
  bool zip = false;

  // The points at which the SDP is written, and the JSON file that has them
  // for the rule 'file'
  Encoding_Points_Rule encoding_points = Encoding_Points_Rule::samplePoints;
  std::filesystem::path encoding_points_file;
  // Bits that the conversion has beyond the precision, for the digits that
  // cancel in the step to the encoding points
  int64_t encoding_extra_precision = 384;

  // The basis of the functional in which the SDP is written. By default the
  // one of the program
  std::variant<std::monostate, New_Working_Basis, Working_Basis_Of_SDP>
    working_basis;
  // Bits that the conversion has beyond the precision, for the digits that
  // cancel in the change of basis
  int64_t working_basis_extra_precision = 384;

  // For a cold start of a feasibility problem: the power a in
  // balance_encoding_scalings.hxx
  std::optional<double> start_measure_exponent;

  // Correct bits of the input, if the caller knows them
  std::optional<int64_t> pmp_precision;

  // Check an estimate of the decimal digits lost to cancellation against the
  // input precision.
  void check_pmp_precision(double digits_lost, const std::string &step) const;

  // Reuse blocks except those of the listed inputs (Reused_SDP.hxx).
  std::filesystem::path reuse_sdp;
  std::vector<std::filesystem::path> replace_inputs;

  Verbosity verbosity = Verbosity::regular;
  // Written to control.json: the program's command line
  std::vector<std::string> command_arguments;

  [[nodiscard]] bool has_encoding_points() const
  {
    return encoding_points != Encoding_Points_Rule::samplePoints;
  }
  [[nodiscard]] bool has_working_basis() const
  {
    return !std::holds_alternative<std::monostate>(working_basis);
  }
  // Keeps the precision of a new basis as the one to require
  void use_working_basis_of(const std::filesystem::path &sdp);
  // The precision of the conversion. The SDP is truncated to precision when
  // it is written.
  [[nodiscard]] int64_t conversion_precision() const;

  // Throws unless the caller set the requested precision.
  void check_precision() const;
  [[nodiscard]] bool is_printing() const;

  // Throws if the parameters do not go together
  void validate() const;

  // The options of the pmp2sdp program for the fields above, bound to them.
  // Their values are the defaults (--output and --precision have none: they
  // are required).
  // A program adds them to its own options_description; the description
  // must not outlive *this.
  boost::program_options::options_description options();
};
}

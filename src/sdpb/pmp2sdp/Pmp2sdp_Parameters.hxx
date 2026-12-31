#pragma once

#include "Block_File_Format.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <boost/program_options.hpp>

#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace Sdpb
{
// Parameters of pmp2sdp() for any program that converts PMP sources to an SDP
struct Pmp2sdp_Parameters
{
  // The precision in bits. The program sets it with
  // Elemental_Environment::set_precision() before it makes its sources;
  // pmp2sdp() checks that it is the current one.
  int precision = 0;
  // The SDP directory (or zip file) to write
  std::filesystem::path output_path;
  // Maximum number of poles in a reduced prefactor (-1: all)
  int64_t max_num_poles = -1;
  Block_File_Format output_format = Block_File_Format::bin;
  bool zip = false;
  Verbosity verbosity = Verbosity::regular;
  // Written to control.json: the program's command line
  std::vector<std::string> command_arguments;

  // --output, --precision, --maxNumPoles, --outputFormat, --zip and
  // --verbosity, bound to the fields above, whose values are the defaults
  // (--output and --precision have none: they are required).
  // A program adds them to its own options_description; the description
  // must not outlive *this.
  boost::program_options::options_description options();
};
}

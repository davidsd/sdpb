#include "Pmp2sdp_Parameters.hxx"

#include "output_paths.hxx"

namespace Sdpb
{
namespace po = boost::program_options;
namespace fs = std::filesystem;

po::options_description Pmp2sdp_Parameters::options()
{
  po::options_description result("pmp2sdp options");
  result.add_options()("output,o",
                       po::value<fs::path>(&output_path)
                         ->required()
                         ->notifier([this](const fs::path &path) {
                           // The name of the profile starts with it too
                           output_path = without_trailing_separator(path);
                         }),
                       "Directory to place output");
  result.add_options()(
    "precision,p", po::value<int>(&precision)->required(),
    "The precision, in the number of bits, for numbers in the "
    "computation. ");
  result.add_options()(
    "maxNumPoles,n",
    po::value<int64_t>(&max_num_poles)->default_value(max_num_poles),
    "Maximum number of poles in reducedPrefactor (-1 means unlimited).\n"
    "pmp2sdp will keep up to maxNumPoles rightmost poles in reducedPrefactor, "
    "which is used for interpolating the PMP.\n"
    "See https://arxiv.org/abs/2509.14307, Section 4.3 for details.");
  result.add_options()(
    "outputFormat,f",
    po::value<Block_File_Format>(&output_format)->default_value(output_format),
    "Output format for SDP blocks. Could be either 'bin' or 'json'");
  result.add_options()("zip,z", po::bool_switch(&zip)->default_value(zip),
                       "Store output to zip file instead of plain directory.");
  result.add_options()(
    "verbosity,v", po::value<Verbosity>(&verbosity)->default_value(verbosity),
    "Verbosity.  0 -> no output, 1 -> regular output, 2 -> debug output, 3 -> "
    "trace output");
  return result;
}
}

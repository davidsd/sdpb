#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/ReportException.hxx"
#include "Pmp2sdp_App_Parameters.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "sdpb/sdpb_util/assert.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

namespace Sdpb
{
namespace po = boost::program_options;
namespace fs = std::filesystem;

Pmp2sdp_App_Parameters::Pmp2sdp_App_Parameters(int argc, char **argv)
{
  for(int arg(0); arg != argc; ++arg)
    {
      parameters.command_arguments.emplace_back(argv[arg]);
    }

  po::options_description options_description("Basic options");
  options_description.add_options()("help,h", "Show this helpful message.");
  options_description.add_options()(
    "input,i", po::value<fs::path>(&input_file)->required(),
    "Mathematica, JSON, CBOR, XML or NSV file with SDP definition");
  // The library's options in the same list, so that --help shows one list
  const auto pmp2sdp_options = parameters.options();
  for(const auto &option : pmp2sdp_options.options())
    options_description.add(option);

  po::positional_options_description positional;
  positional.add("precision", 1);
  positional.add("input", 1);
  positional.add("output", 1);

  try
    {
      po::variables_map variables_map;

      po::store(po::command_line_parser(argc, argv)
                  .options(options_description)
                  .positional(positional)
                  .run(),
                variables_map);

      if(variables_map.count("help") != 0)
        {
          if(mpi::Rank() == 0)
            Output(options_description);
          return;
        }

      po::notify(variables_map);

      SDPB_ASSERT(fs::exists(input_file),
                  "Input file does not exist: ", input_file);
      SDPB_ASSERT(!fs::is_directory(input_file) && input_file != ".",
                  "Input file is a directory, not a file:", input_file);
    }
  catch(po::error &e)
    {
      ReportException(e);
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
}
bool Pmp2sdp_App_Parameters::is_valid() const
{
  return !input_file.empty();
}
}

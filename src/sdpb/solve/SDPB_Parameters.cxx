#include "SDPB_Parameters.hxx"

#include <ostream>

namespace Sdpb
{
namespace fs = std::filesystem;
namespace po = boost::program_options;

SDPB_Parameters::SDPB_Parameters(const Environment &env) : solver(env) {}

po::options_description SDPB_Parameters::options()
{
  po::options_description result("SDPB options");
  result.add_options()(
    "outDir,o", po::value<fs::path>(&out_directory),
    "The results (out.txt, out.json) and the solution are saved to this "
    "directory. Defaults to sdpDir with '_out' appended.");
  result.add_options()(
    "noFinalCheckpoint",
    po::bool_switch(&no_final_checkpoint)->default_value(no_final_checkpoint),
    "Don't save a final checkpoint after terminating (useful when "
    "debugging).");
  result.add_options()(
    "writeSolution",
    po::value<std::string>()
      ->notifier(
        [this](const std::string &s) { write_solution = Write_Solution(s); })
      ->default_value(write_solution.input_string),
    "A comma separated list of vectors and matrices to write into the output "
    "directory.  The default only writes the vectors 'x' and 'y' "
    "(only 'x' for SDPA problems). "
    "If you add 'z', SDPB will also write the vector z "
    "restored from y with the help of sdp/normalization.json. "
    "If you add the 'X' and 'Y' matrices, then the output directory can be "
    "used as a final text checkpoint. "
    "Runs started from text checkpoints will very close to, but "
    "not bitwise identical to, the original run.\nTo only output the result "
    "(because, for example, you only want to know if SDPB found a primal "
    "feasible point), set this to an empty string.\nFor SDPA problems, "
    "only 'x', 'X' and 'Y' are available.");
  result.add_options()(
    "procGranularity",
    po::value<size_t>(&proc_granularity)->default_value(proc_granularity),
    "procGranularity must evenly divide number of processes per node.\n\n"
    "The minimum number of cores in a group, used during load balancing.\n"
    "Pros of setting procGranularity > 1:\n"
    "- --procGranularity=2 or --procGranularity=4 "
    "prevents group size from being a prime number (e.g. 11 or 13).\n"
    "  Prime numbers lead to 1D grids (e.g. 11x1 or 13x1), "
    "which could be bad for performance and memory (e.g. in El::Trsm()).\n"
    "  This can be important for large blocks.\n"
    "Cons: \n"
    "- Load balancing may become worse.\n"
    "- Small blocks are assigned to larger groups, "
    "which introduces extra performance overhead.");
  result.add_options()(
    "verbosity", po::value<Verbosity>(&verbosity)->default_value(verbosity),
    "Verbosity.  0 -> no output, 1 -> regular output, 2 -> debug output, 3 -> "
    "trace output");
  return result;
}

std::ostream &operator<<(std::ostream &os, const SDPB_Parameters &p)
{
  os << "out directory   : " << p.out_directory << '\n'
     << "\nParameters:\n"
     << p.solver << "noFinalCheckpoint            = " << p.no_final_checkpoint
     << '\n'
     << "writeSolution                = " << p.write_solution << '\n'
     << "procGranularity              = " << p.proc_granularity << '\n'
     << "verbosity                    = " << static_cast<int>(p.verbosity)
     << '\n';
  return os;
}
}

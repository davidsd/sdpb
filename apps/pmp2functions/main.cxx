#include "Pmp2functions_Parameters.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/pmp_read/pmp_read.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/program_options.hpp>
#include <filesystem>

namespace Sdpb
{
namespace fs = std::filesystem;
namespace po = boost::program_options;

void write_functions(const fs::path &output_path,
                     const Polynomial_Matrix_Program &pmp);
}

using namespace Sdpb;

int main(int argc, char **argv)
{
  Environment env(argc, argv);

  try
    {
      // TODO fix parallel
      if(mpi::Size() > 1)
        SDPB_RUNTIME_ERROR("pmp2functions cannot work in parallel!");

      const Pmp2functions_Parameters parameters(argc, argv);
      if(!parameters.is_valid())
        return 0;

      Environment::set_precision(parameters.precision);

      Timers timers(env, parameters.verbosity);
      const auto pmp = read_polynomial_matrix_program(
        env, parameters.input_file, parameters.max_num_poles,
        parameters.verbosity, timers);
      write_functions(parameters.output_path, pmp);
    }
  catch(std::exception &e)
    {
      std::cerr << "Error: " << e.what() << "\n" << std::flush;
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      std::cerr << "Unknown Error\n" << std::flush;
      mpi::Abort(mpi::COMM_WORLD, 1);
    }
}

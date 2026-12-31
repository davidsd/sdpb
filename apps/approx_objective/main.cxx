#include "Approx_Objective.hxx"
#include "Approx_Parameters.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpb_util/json/to_json_string.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <El.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

void setup_solver(const Environment &env, const Block_Info &block_info,
                  const El::Grid &grid, const SDP &sdp,
                  const Approx_Parameters &parameters,
                  Block_Diagonal_Matrix &schur_complement_cholesky,
                  Block_Matrix &schur_off_diagonal,
                  El::DistMatrix<El::BigFloat> &Q);

void write_solver_state(const std::vector<size_t> &block_indices,
                        const fs::path &solution_dir,
                        const Block_Diagonal_Matrix &schur_complement_cholesky,
                        const Block_Matrix &schur_off_diagonal,
                        const El::DistMatrix<El::BigFloat> &Q);

std::vector<std::pair<std::string, Approx_Objective>>
linear_approximate_objectives(const Block_Info &block_info,
                              const El::Grid &grid, const SDP &sdp,
                              const Block_Vector &x, const Block_Vector &y,
                              const fs::path &input_path);

std::vector<std::pair<std::string, Approx_Objective>>
quadratic_approximate_objectives(
  const Block_Info &block_info, const El::Grid &grid, const SDP &sdp,
  const Block_Vector &x, const Block_Vector &y,
  const Block_Diagonal_Matrix &schur_complement_cholesky,
  const Block_Matrix &schur_off_diagonal,
  const El::DistMatrix<El::BigFloat> &Q, const fs::path &input_path);
}

using namespace Sdpb;

int main(int argc, char **argv)
{
  Environment env(argc, argv);

  try
    {
      Approx_Parameters parameters(argc, argv, env);
      if(!parameters.is_valid())
        {
          return 0;
        }

      // Print command line
      if(parameters.verbosity >= Verbosity::debug && El::mpi::Rank() == 0)
        {
          std::vector<std::string> arg_list(argv, argv + argc);
          for(const auto &arg : arg_list)
            std::cout << arg << " ";
          std::cout << std::endl;
        }

      Environment::set_precision(parameters.precision);
      // The solution's block timings, if it has them (else default costs)
      fs::path block_timings_path = parameters.solution_dir / "block_timings";
      if(!fs::exists(block_timings_path))
        block_timings_path.clear();
      const auto block_info = Block_Info::create(
        env, parameters.sdp_path, block_timings_path,
        parameters.proc_granularity, parameters.verbosity);

      El::Grid grid(block_info.mpi_comm.value);
      // TODO use timers also below
      Timers timers(env, parameters.verbosity);
      SDP sdp(parameters.sdp_path, block_info, grid, timers);

      std::vector<size_t> block_offsets(sdp.free_var_matrix.blocks.size() + 1,
                                        0);
      for(size_t p(0); p < sdp.free_var_matrix.blocks.size(); ++p)
        {
          block_offsets[p + 1]
            = block_offsets[p] + sdp.free_var_matrix.blocks[p].Height();
        }

      Block_Vector x(block_info.schur_block_sizes(), block_info.block_indices,
                     grid),
        y(std::vector<size_t>(block_info.num_points.size(),
                              sdp.dual_objective_b.Height()),
          block_info.block_indices, grid);
      for(size_t block = 0; block != block_info.block_indices.size(); ++block)
        {
          size_t block_index(block_info.block_indices.at(block));
          read_text_block(x.blocks.at(block), parameters.solution_dir, "x_",
                          block_index);
          read_text_block(y.blocks.at(block),
                          parameters.solution_dir / "y.txt");
        }

      std::vector<std::pair<std::string, Approx_Objective>> approx_objectives;
      if(parameters.linear_only)
        {
          if(!parameters.new_sdp_path.empty())
            {
              approx_objectives = linear_approximate_objectives(
                block_info, grid, sdp, x, y, parameters.new_sdp_path);
            }
        }
      else
        {
          Block_Diagonal_Matrix schur_complement_cholesky(
            block_info.schur_block_sizes(), block_info.block_indices, grid);
          Block_Matrix schur_off_diagonal(sdp.free_var_matrix);
          El::DistMatrix<El::BigFloat> Q(sdp.dual_objective_b.Height(),
                                         sdp.dual_objective_b.Height());

          setup_solver(env, block_info, grid, sdp, parameters,
                       schur_complement_cholesky, schur_off_diagonal, Q);
          if(parameters.write_solver_state)
            {
              write_solver_state(
                block_info.block_indices, parameters.solution_dir,
                schur_complement_cholesky, schur_off_diagonal, Q);
            }
          if(!parameters.new_sdp_path.empty())
            {
              approx_objectives = quadratic_approximate_objectives(
                block_info, grid, sdp, x, y, schur_complement_cholesky,
                schur_off_diagonal, Q, parameters.new_sdp_path);
            }
        }
      if(El::mpi::Rank() == 0)
        {
          set_stream_precision(std::cout);
          std::cout << "[\n";
          for(auto iter(approx_objectives.begin());
              iter != approx_objectives.end(); ++iter)
            {
              if(iter != approx_objectives.begin())
                {
                  std::cout << ",\n";
                }
              std::cout << "  {\n"
                        << "    \"path\": " << to_json_string(iter->first)
                        << ",\n"
                        << "    \"objective\": \"" << iter->second.objective
                        << "\",\n"
                        << "    \"d_objective\": \""
                        << iter->second.d_objective;
              if(!parameters.linear_only)
                {
                  std::cout << "\",\n"
                            << "    \"dd_objective\": \""
                            << iter->second.dd_objective;
                }
              std::cout << "\"\n"
                        << "  }";
            }
          std::cout << "\n]\n";
        }
    }
  catch(std::exception &e)
    {
      El::ReportException(e);
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
}

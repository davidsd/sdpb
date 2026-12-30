#include "iterations_json.hxx"

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <fstream>
#include <limits>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
void move_old_iterations_json(const fs::path &iterations_json_path,
                              const Verbosity &verbosity)
{
  // Copy old out/iterations.json e.g. to out/iterations.0.json,
  // Do the same for out/c_minus_By/
  if(!fs::exists(iterations_json_path))
    return;
  const auto parent_dir = iterations_json_path.parent_path();
  const auto c_minus_By_dir_path = parent_dir / "c_minus_By";
  for(size_t index = 0; index < std::numeric_limits<size_t>::max(); ++index)
    {
      const fs::path backup_path
        = parent_dir / ("iterations." + std::to_string(index) + ".json");
      if(!fs::exists(backup_path))
        {
          if(verbosity >= Verbosity::debug)
            Output("Move old ", iterations_json_path, " to ", backup_path);
          fs::rename(iterations_json_path, backup_path);

          // move old c_minus_By
          if(fs::exists(c_minus_By_dir_path))
            {
              auto c_minus_By_dir_backup_path = c_minus_By_dir_path;
              c_minus_By_dir_backup_path.replace_extension(
                "." + std::to_string(index));
              if(verbosity >= Verbosity::debug)
                Output("Move old ", c_minus_By_dir_path, " to ",
                       c_minus_By_dir_backup_path);
              if(fs::exists(c_minus_By_dir_backup_path))
                SDPB_PRINT_WARNING(c_minus_By_dir_backup_path,
                                   " exists and will be overwritten");
              fs::rename(c_minus_By_dir_path, c_minus_By_dir_backup_path);
            }

          break;
        }
    }
}
}

void open_iterations_json(const fs::path &iterations_json_path,
                          const Verbosity &verbosity)
{
  if(iterations_json_path.empty())
    return;
  rethrow_on_all_processes("Opening iterations.json", [&] {
    if(mpi::Rank() != 0)
      return;
    move_old_iterations_json(iterations_json_path, verbosity);

    // Open JSON array
    std::ofstream iterations_json;
    iterations_json.open(iterations_json_path);
    if(iterations_json.good())
      iterations_json << "[";
    else
      SDPB_PRINT_WARNING("Cannot write to ", iterations_json_path);
  });
}

void close_iterations_json(const fs::path &iterations_json_path)
{
  if(iterations_json_path.empty() || mpi::Rank() != 0)
    return;
  std::ofstream iterations_json;
  iterations_json.open(iterations_json_path, std::ios::app);
  if(iterations_json.good())
    iterations_json << "\n]";
}
}

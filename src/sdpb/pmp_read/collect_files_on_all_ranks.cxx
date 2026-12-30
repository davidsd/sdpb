#include "collect_files_on_all_ranks.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "pmp_read.hxx"
#include "sdpb/sdpb_util/Byte_Buffer.hxx"
#include "sdpb/sdpb_util/gather_bytes.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <string>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
// The files as the lists give them, not canonical
void expand_nsv(const fs::path &file, std::vector<std::string> &output,
                const std::function<void(const fs::path &)> &on_list)
{
  if(file.empty())
    return;
  if(file.extension() == ".nsv")
    {
      if(on_list)
        on_list(file);
      for(const auto &inner_file : read_nsv_file_list(file))
        expand_nsv(inner_file, output, on_list);
    }
  else
    {
      output.push_back(file.string());
    }
}

// Rank 0's paths on every rank
std::vector<std::string>
broadcast(const std::vector<std::string> &paths, const mpi::Comm &comm)
{
  Byte_Writer writer;
  if(comm.Rank() == 0)
    writer.put(paths);
  const auto bytes = all_gather_bytes(writer.bytes(), comm.comm);
  return Byte_Reader(bytes).get<std::vector<std::string>>();
}

// Element rank + i * comm.Size() of the result is this rank's paths[i]
std::vector<std::string>
all_gather_round_robin(const std::vector<std::string> &paths,
                       const size_t total_size, const mpi::Comm &comm)
{
  Byte_Writer writer;
  writer.put(paths);
  const auto bytes = all_gather_bytes(writer.bytes(), comm.comm);

  std::vector<std::string> result(total_size);
  Byte_Reader reader(bytes);
  for(int rank = 0; rank < comm.Size(); ++rank)
    {
      auto rank_paths = reader.get<std::vector<std::string>>();
      for(size_t i = 0; i < rank_paths.size(); ++i)
        result.at(rank + i * comm.Size()) = std::move(rank_paths.at(i));
    }
  return result;
}
}

std::vector<fs::path>
collect_files_on_all_ranks(const std::vector<fs::path> &input_files,
                           const std::function<void(const fs::path &)> &on_list)
{
  const auto &comm = mpi::COMM_WORLD;

  std::vector<std::string> files;
  if(comm.Rank() == 0)
    for(const auto &file : input_files)
      expand_nsv(file, files, on_list);
  files = broadcast(files, comm);

  std::vector<std::string> canonical_files;
  for(size_t i = comm.Rank(); i < files.size(); i += comm.Size())
    canonical_files.push_back(
      weakly_canonical(fs::path(files.at(i))).string());
  files = all_gather_round_robin(canonical_files, files.size(), comm);

  return {files.begin(), files.end()};
}
}

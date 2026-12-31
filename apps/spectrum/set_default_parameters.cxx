#include "sdpb/pmp/PMP_Info.hxx"
#include "sdpb/sdp_solve/read_text_block.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/sdpb_elemental/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/algorithm/string.hpp>
#include <rapidjson/document.h>
#include <rapidjson/error/en.h>
#include <rapidjson/istreamwrapper.h>

#include <fstream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
El::BigFloat read_duality_gap_out_json(const fs::path &out_json_path)
{
  std::ifstream is(out_json_path);
  SDPB_ASSERT(is.good(), "Failed to open ", out_json_path);
  rapidjson::IStreamWrapper wrapper(is);
  rapidjson::Document document;
  document.ParseStream(wrapper);
  SDPB_ASSERT(!document.HasParseError(), "Failed to parse ", out_json_path,
              ": ", rapidjson::GetParseError_En(document.GetParseError()),
              " at offset ", document.GetErrorOffset());
  SDPB_ASSERT(document.IsObject() && document.HasMember("dualityGap")
                && document["dualityGap"].IsString(),
              "Cannot find dualityGap in ", out_json_path);
  return El::BigFloat(document["dualityGap"].GetString());
}

El::BigFloat read_duality_gap_out_txt(const fs::path &out_txt_path)
{
  std::ifstream is(out_txt_path);
  SDPB_ASSERT(is.good(), "Failed to open ", out_txt_path);
  std::string line;
  while(std::getline(is, line))
    {
      std::vector<std::string> tokens;
      boost::split(tokens, line, boost::is_any_of("=;"));
      for(auto &token : tokens)
        boost::trim(token);

      if(tokens.empty())
        break;
      if(tokens[0] != "dualityGap")
        continue;
      const auto duality_gap = El::BigFloat(tokens[1]);
      return duality_gap;
    }
  SDPB_RUNTIME_ERROR("Cannot find dualityGap in ", out_txt_path);
}

// out.json, or out.txt for solutions written before out.json.
// SDPB writes out.json after out.txt. If out.txt is newer, an SDPB version
// without out.json has run in this directory since, and out.json is stale.
El::BigFloat read_duality_gap_impl(const fs::path &solution_dir)
{
  const auto out_json_path = solution_dir / "out.json";
  const auto out_txt_path = solution_dir / "out.txt";
  if(fs::exists(out_json_path))
    {
      if(!fs::exists(out_txt_path)
         || fs::last_write_time(out_txt_path)
              <= fs::last_write_time(out_json_path))
        return read_duality_gap_out_json(out_json_path);
      SDPB_PRINT_WARNING(out_txt_path, " is newer than ", out_json_path,
                         ", reading dualityGap from ", out_txt_path);
    }
  return read_duality_gap_out_txt(out_txt_path);
}

El::BigFloat read_duality_gap(const fs::path &solution_dir, Timers &timers)
{
  Scoped_Timer timer(timers, "read_duality_gap");
  El::BigFloat duality_gap;
  if(El::mpi::Rank() == 0)
    duality_gap = read_duality_gap_impl(solution_dir);
  El::mpi::Broadcast(duality_gap, 0, El::mpi::COMM_WORLD);
  return duality_gap;
}
}

void set_default_parameters(
  const std::filesystem::path &solution_dir, const PMP_Info &pmp_info,
  const bool &need_lambda, const Verbosity &verbosity, Timers &timers,
  std::optional<Boost_Float> &threshold,
  std::optional<El::BigFloat> &min_eigenvalue_ratio)
{
  const bool need_threshold = !threshold.has_value();

  const bool need_min_eigenvalue_ratio = [&] {
    if(min_eigenvalue_ratio.has_value())
      return false;
    // --minEigenvalueRatio needed only in compute_lambda
    if(!need_lambda)
      return false;
    // --minEigenvalueRatio is not needed for 1x1 blocks.
    size_t max_block_dim = 0;
    for(const auto &block : pmp_info.blocks)
      max_block_dim = std::max(max_block_dim, block.dim);
    max_block_dim
      = El::mpi::AllReduce(max_block_dim, El::mpi::MAX, El::mpi::COMM_WORLD);
    return max_block_dim > 1;
  }();

  if(!need_threshold && !need_min_eigenvalue_ratio)
    return;

  // Read dualityGap
  const auto sqrt_duality_gap
    = El::Sqrt(read_duality_gap(solution_dir, timers));
  if(El::mpi::Rank() == 0)
    {
      SDPB_ASSERT(sqrt_duality_gap >= 0 && sqrt_duality_gap <= 1,
             "sqrt(dualityGap)=", sqrt_duality_gap,
             " is expected to be in range [0,1]");
    }
  // Wait for checks performed at rank=0
  El::mpi::Barrier();

  // --threshold = sqrt(dualityGap)
  if(need_threshold)
    {
      threshold.emplace(to_Boost_Float(sqrt_duality_gap));
      if(El::mpi::Rank() == 0 && verbosity >= Verbosity::regular)
        {
          El::Output("Setting --threshold to sqrt(dualityGap)=",
                     sqrt_duality_gap);
        }
    }

  // --minEigenvalueRatio=sqrt(dualityGap)
  if(need_min_eigenvalue_ratio)
    {
      min_eigenvalue_ratio.emplace(sqrt_duality_gap);
      if(El::mpi::Rank() == 0 && verbosity >= Verbosity::regular)
        {
          El::Output("Setting --minEigenvalueRatio to sqrt(dualityGap)=",
                     sqrt_duality_gap);
        }
    }
}
}

#pragma once

#include "sdpb/sdp_solve/SDP/read_objectives.hxx"
#include "sdpb/sdpb_util/Archive_Reader.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <fstream>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <boost/algorithm/string/predicate.hpp>

namespace Sdpb
{
inline void parse_block_info_json(const size_t &block_index,
                                  std::istream &block_info_stream,
                                  std::vector<size_t> &dimensions,
                                  std::vector<size_t> &num_points)
{
  rapidjson::IStreamWrapper wrapper(block_info_stream);
  rapidjson::Document document;
  document.ParseStream(wrapper);
  const size_t dim_value = document["dim"].GetInt64();
  const size_t num_points_value = document["num_points"].GetInt64();
  SDPB_ASSERT(dim_value != 0 && num_points_value != 0,
              "Unable to parse block_", block_index, ": dim=", dim_value,
              ", num_points=", num_points_value);

  dimensions.at(block_index) = dim_value;
  num_points.at(block_index) = num_points_value;
}

inline size_t parse_num_blocks(std::istream &control_stream)
{
  rapidjson::IStreamWrapper wrapper(control_stream);
  rapidjson::Document document;
  document.ParseStream(wrapper);
  const int count = document["num_blocks"].GetInt();
  SDPB_ASSERT(count > 0, "num_blocks must be positive");
  return count;
}

inline void read_block_info(const std::filesystem::path &sdp_path,
                            std::vector<size_t> &dimensions,
                            std::vector<size_t> &num_points)
{
  if(is_regular_file(sdp_path))
    {
      const size_t num_blocks([&] {
        Archive_Reader reader(sdp_path);
        while(reader.next_entry())
          {
            using namespace std::string_literals;
            if("control.json"s == archive_entry_pathname(reader.entry_ptr))
              {
                std::istream stream(&reader);
                return parse_num_blocks(stream);
              }
          }
        SDPB_RUNTIME_ERROR("Unable to find control.json in sdp input file");
      }());

      dimensions.resize(num_blocks);
      num_points.resize(num_blocks);

      const std::string prefix("block_info_");
      Archive_Reader reader(sdp_path);
      size_t processed_count = 0;
      while(reader.next_entry())
        {
          const std::string pathname(archive_entry_pathname(reader.entry_ptr));
          if(!boost::algorithm::starts_with(pathname, prefix))
            continue;
          const size_t blockIndex(std::stoll(pathname.substr(prefix.size())));
          SDPB_ASSERT(blockIndex < num_blocks,
                      "Invalid block number for entry '", pathname, "' in '",
                      sdp_path, ". The block number must be between 0 and ",
                      num_blocks - 1, ".");
          std::istream stream(&reader);
          parse_block_info_json(blockIndex, stream, dimensions, num_points);
          processed_count++;
          if(processed_count == num_blocks)
            break;
        }
      for(size_t block_index(0); block_index != num_blocks; ++block_index)
        {
          SDPB_ASSERT(
            dimensions.at(block_index) > 0 && num_points.at(block_index) > 0,
            "Missing block ", block_index, " from sdp path: ", sdp_path);
        }
    }
  else
    {
      const size_t num_blocks([&]() {
        const auto control_path = sdp_path / "control.json";
        std::ifstream control_stream(control_path);
        SDPB_ASSERT(control_stream.good(), "Failed to open ", control_path);
        return parse_num_blocks(control_stream);
      }());

      dimensions.resize(num_blocks);
      num_points.resize(num_blocks);
      for(size_t block(0); block != num_blocks; ++block)
        {
          std::filesystem::path block_info_path(
            sdp_path / ("block_info_" + std::to_string(block) + ".json"));
          std::ifstream block_stream(block_info_path);
          SDPB_ASSERT(block_stream.good(), "Failed to open ", block_info_path);
          parse_block_info_json(block, block_stream, dimensions, num_points);
        }
    }
}

// read dual_dimension from SDP/objectives.json
inline size_t read_dual_dimension(const Environment &env,
                                  const std::filesystem::path &sdp_path)
{
  int dual_dimension = 0;
  // To reduce
  if(mpi::Rank() == 0)
    {
      Timers timers(env, Verbosity::none);
      BigFloat objective_const;
      Matrix dual_objective_b;
      read_objectives(sdp_path, objective_const, dual_objective_b, timers);
      dual_dimension = dual_objective_b.Height();
    }
  mpi::Broadcast(dual_dimension, 0, mpi::COMM_WORLD);
  return dual_dimension;
}
}

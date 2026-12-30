#pragma once

#include "sdpb/sdp_solve/SDP/read_objectives.hxx"
#include "sdpb/sdpb_util/Archive_Reader.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <fstream>

#include <boost/algorithm/string/predicate.hpp>
#include <string>
#include <vector>

namespace Sdpb
{
inline rapidjson::Document
read_json_object(std::istream &stream, const std::string &name)
{
  auto document = read_json_document(stream, name);
  SDPB_ASSERT(document.IsObject(), name, " must be a JSON object");
  return document;
}

inline size_t
get_positive_int(const rapidjson::Document &document,
                 const std::string &document_name, const char *field)
{
  const auto it = document.FindMember(field);
  SDPB_ASSERT(it != document.MemberEnd(), document_name, " has no ", field);
  SDPB_ASSERT(it->value.IsInt() && it->value.GetInt() > 0, field, " in ",
              document_name, " must be a positive integer");
  return it->value.GetInt();
}

inline void parse_block_info_json(const size_t &block_index,
                                  std::istream &block_info_stream,
                                  std::vector<size_t> &dimensions,
                                  std::vector<size_t> &num_points)
{
  const std::string name = "block_info_" + std::to_string(block_index);
  const auto document = read_json_object(block_info_stream, name);
  dimensions.at(block_index) = get_positive_int(document, name, "dim");
  num_points.at(block_index) = get_positive_int(document, name, "num_points");
}

// control.json of an SDP in a directory or in an archive
inline rapidjson::Document
read_control_json(const std::filesystem::path &sdp_path)
{
  using namespace std::string_literals;
  if(!is_regular_file(sdp_path))
    {
      const auto control_path = sdp_path / "control.json";
      std::ifstream control_stream(control_path);
      SDPB_ASSERT(control_stream.good(), "Failed to open ", control_path);
      return read_json_object(control_stream, control_path.string());
    }
  Archive_Reader reader(sdp_path);
  while(reader.next_entry())
    if("control.json"s == archive_entry_pathname(reader.entry_ptr))
      {
        std::istream stream(&reader);
        return read_json_object(stream,
                                "control.json in " + sdp_path.string());
      }
  SDPB_RUNTIME_ERROR("Unable to find control.json in sdp input file");
}

inline size_t read_num_blocks(const std::filesystem::path &sdp_path)
{
  return get_positive_int(read_control_json(sdp_path),
                          "control.json in " + sdp_path.string(),
                          "num_blocks");
}

inline void read_block_info(const std::filesystem::path &sdp_path,
                            std::vector<size_t> &dimensions,
                            std::vector<size_t> &num_points)
{
  if(is_regular_file(sdp_path))
    {
      const size_t num_blocks = read_num_blocks(sdp_path);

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
      const size_t num_blocks = read_num_blocks(sdp_path);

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
// Collective, throws on all processes
inline size_t read_dual_dimension(const Environment &env,
                                  const std::filesystem::path &sdp_path)
{
  int dual_dimension = 0;
  rethrow_on_all_processes("Reading the objectives", [&] {
    if(mpi::Rank() != 0)
      return;
    Timers timers(env, Verbosity::none);
    BigFloat objective_const;
    Matrix dual_objective_b;
    read_objectives(sdp_path, objective_const, dual_objective_b, timers);
    dual_dimension = dual_objective_b.Height();
  });
  mpi::Broadcast(dual_dimension, 0, mpi::COMM_WORLD);
  return dual_dimension;
}
}

#include "sdpb/sdpb_util/BuildString.hxx"
#include "Reused_SDP.hxx"

#include "Block_Settings.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "SDP_Files.hxx"
#include "apply_encoding_points.hxx"
#include "working_basis/Basis_Change.hxx"
#include "pmp2sdp.hxx"
#include "sdpb/pmp_read/collect_files_on_all_ranks.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <algorithm>
#include <fstream>
#include <set>
#include <sstream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
std::string read_file(const fs::path &path)
{
  std::ifstream input(path, std::ios::binary);
  SDPB_ASSERT(input.good(), "--reuseSdp: cannot open ", path);
  std::stringstream text;
  text << input.rdbuf();
  return text.str();
}

// The file's text on all ranks, read by rank 0
std::string read_file_and_broadcast(const fs::path &path)
{
  std::string text;
  if(mpi::Rank() == 0)
    text = read_file(path);
  mpi::Broadcast(text, 0);
  return text;
}

Block_Log2 read_block_log2(const rapidjson::Value &object, const char *name)
{
  SDPB_ASSERT(object.HasMember(name) && object[name].IsArray(),
              "--reuseSdp: control.json has no array encoding_scale.", name,
              ": write that SDP again with this pmp2sdp");
  Block_Log2 result;
  for(const auto &pair : object[name].GetArray())
    {
      SDPB_ASSERT(pair.IsArray() && pair.Size() == 2 && pair[0].IsUint64()
                    && pair[1].IsNumber(),
                  "--reuseSdp: control.json: encoding_scale.", name,
                  " has an element that is not a pair of a block's index and "
                  "a number");
      result.emplace_back(pair[0].GetUint64(), pair[1].GetDouble());
    }
  return result;
}

// The text of each element of a JSON array of objects
std::vector<std::string> split_json_array(const std::string &text)
{
  std::vector<std::string> result;
  size_t pos = text.find('[');
  SDPB_ASSERT(pos != std::string::npos, "pmp_info.json: '[' not found");
  ++pos;
  int depth = 0;
  bool in_string = false;
  size_t begin = 0;
  for(; pos < text.size(); ++pos)
    {
      const char c = text[pos];
      if(in_string)
        {
          if(c == '\\')
            ++pos;
          else if(c == '"')
            in_string = false;
          continue;
        }
      if(c == '"')
        in_string = true;
      else if(c == '{' || c == '[')
        {
          if(depth == 0)
            {
              SDPB_ASSERT(c == '{', "pmp_info.json: expected an object");
              begin = pos;
            }
          ++depth;
        }
      else if(c == '}' || c == ']')
        {
          if(depth == 0)
            {
              SDPB_ASSERT(c == ']', "pmp_info.json: unbalanced braces");
              return result;
            }
          --depth;
          if(depth == 0)
            result.push_back(text.substr(begin, pos + 1 - begin));
        }
    }
  SDPB_RUNTIME_ERROR("pmp_info.json: unterminated array");
}

// How each entry of pmp_info.json begins
const std::string index_prefix = "{\"index\":";
}

Reused_SDP::Reused_SDP(const Pmp2sdp_Parameters &parameters)
    : old_sdp(parameters.reuse_sdp)
{
  if(mpi::Rank() == 0)
    SDPB_ASSERT(fs::is_directory(old_sdp),
                "--reuseSdp: not a directory: ", old_sdp);
  read_control_json(read_file_and_broadcast(control_path(old_sdp)),
                    parameters);
  read_pmp_info_json(read_file_and_broadcast(pmp_info_path(old_sdp)));
  // Keep one mapping for both the reader and the writer. An empty vector
  // means that this file must be read even if it had blocks in the old SDP.
  const auto replacements = collect_files_on_all_ranks(
    parameters.replace_inputs, [&](const fs::path &list) {
      check_input_outlives_output(list, parameters);
    });
  SDPB_ASSERT(!replacements.empty(), "--replaceInput: empty list");
  for(const auto &input : replacements)
    old_blocks_by_input[input].clear();
}

void Reused_SDP::read_control_json(const std::string &text,
                                   const Pmp2sdp_Parameters &parameters)
{
  const auto path = control_path(old_sdp);
  const auto document = parse_json_document(text, path.string());
  SDPB_ASSERT(document.IsObject(), "--reuseSdp: invalid ", path);
  SDPB_ASSERT(document.HasMember("normalization_hash")
                && document["normalization_hash"].IsString(),
              "--reuseSdp needs normalization_hash in ", path,
              ": write that SDP again with this pmp2sdp");
  old_normalization_hash = document["normalization_hash"].GetString();
  const auto old_settings = read_block_settings(text);
  SDPB_ASSERT(old_settings.has_value(), "--reuseSdp needs \"settings\" in ",
              path, ": write that SDP again with this pmp2sdp");
  Block_Settings settings(parameters);
  // with_basis_of() will give the new SDP the old one's working basis
  if(old_settings->has_working_basis())
    settings.working_basis_extra_precision
      = parameters.working_basis_extra_precision;
  check_same_settings(*old_settings, settings);

  old_problem = read_sdp_problem_record(document, old_sdp);
  SDPB_ASSERT(old_problem.has_value(), "--reuseSdp needs \"problem\" in ",
              path, ": write that SDP again with this pmp2sdp");
  if(old_settings->has_working_basis())
    {
      const auto basis_json_path = old_sdp / "frame" / "frame.json";
      const auto basis_json = parse_json_document(
        read_file_and_broadcast(basis_json_path), basis_json_path.string());
      constexpr auto checked = "checked_each_component_at_each_point";
      SDPB_ASSERT(basis_json.IsObject() && basis_json.HasMember(checked)
                    && basis_json[checked].IsTrue(),
                  "--reuseSdp: the old converter did not check cancellation "
                  "at each point. Convert in full with --workingBasisFrom.");
      for(const auto key : {"block_digits_lost", "converted_scale_log2"})
        SDPB_ASSERT(basis_json.IsObject() && basis_json.HasMember(key)
                      && basis_json[key].IsArray(),
                    "--reuseSdp: missing ", key, " in ", basis_json_path,
                    ". Convert the program in full with --workingBasisFrom.");
      for(const auto &loss : basis_json["block_digits_lost"].GetArray())
        {
          SDPB_ASSERT(loss.IsNumber() && loss.GetDouble() >= 0,
                      basis_json_path);
          old_block_digits_lost.push_back(loss.GetDouble());
        }
      for(const auto &scale : basis_json["converted_scale_log2"].GetArray())
        {
          SDPB_ASSERT(scale.IsInt64(), basis_json_path);
          old_initial_scale_log2.push_back(scale.GetInt64());
        }
      SDPB_ASSERT(!old_block_digits_lost.empty(), basis_json_path);
      if(parameters.has_encoding_points())
        SDPB_ASSERT_EQUAL(old_initial_scale_log2.size(),
                          old_block_digits_lost.size(), basis_json_path);
    }
  else if(document.HasMember("initial_scale_log2"))
    for(const auto &value : document["initial_scale_log2"].GetArray())
      old_initial_scale_log2.push_back(value.GetInt64());

  if(document.HasMember("encoding_scale"))
    {
      const auto &scale = document["encoding_scale"];
      old_encoding_scale = {read_block_log2(scale, "encoded"),
                            read_block_log2(scale, "degree_0")};
    }
  if(!old_settings->has_working_basis()
     && parameters.encoding_points == Encoding_Points_Rule::poleQuadrature)
    SDPB_ASSERT(old_encoding_scale.has_value(),
                "--reuseSdp with --encodingPoints poleQuadrature needs "
                "encoding_scale in ",
                path, ": write that SDP again with this pmp2sdp");
}

void Reused_SDP::read_pmp_info_json(const std::string &text)
{
  const auto path = pmp_info_path(old_sdp);
  auto entries = split_json_array(text);
  for(size_t i = 0; i < entries.size(); ++i)
    {
      const auto &entry = entries[i];
      SDPB_ASSERT(entry.rfind(index_prefix, 0) == 0, "--reuseSdp: entry ", i,
                  " of ", path, " does not start with ", index_prefix);
      const auto document = parse_json_document(entry, path.string());
      SDPB_ASSERT_EQUAL(static_cast<size_t>(document["index"].GetInt()), i,
                        "--reuseSdp: the entries must be in the order of "
                        "their indices in ",
                        path);
      old_blocks_by_input[document["path"].GetString()].push_back(i);
      old_has_factors.push_back(document.HasMember("startMeasureFactors"));
    }
  if(has_working_basis())
    SDPB_ASSERT_EQUAL(old_block_digits_lost.size(), entries.size(), path);
  if(mpi::Rank() == 0)
    pmp_info_entries = std::move(entries);
}

Pmp2sdp_Parameters
with_basis_of(const Reused_SDP &reuse, Pmp2sdp_Parameters parameters)
{
  if(!reuse.has_working_basis())
    return parameters;
  if(const auto *other
     = std::get_if<Working_Basis_Of_SDP>(&parameters.working_basis))
    SDPB_ASSERT(fs::equivalent(other->sdp, reuse.old_sdp),
                "--workingBasisFrom must be the SDP given to --reuseSdp");
  else
    {
      parameters.use_working_basis_of(reuse.old_sdp);
      parameters.command_arguments.insert(
        parameters.command_arguments.end(),
        {"--workingBasisFrom", reuse.old_sdp.string()});
    }
  parameters.validate();
  return parameters;
}

std::optional<size_t> Reused_SDP::num_matrices(const fs::path &input) const
{
  const auto it = old_blocks_by_input.find(input);
  SDPB_ASSERT(it != old_blocks_by_input.end(), "--reuseSdp: ", input,
              " has no blocks in ", old_sdp, ". List it in --replaceInput.");
  if(it->second.empty())
    return std::nullopt;
  return it->second.size();
}

void Reused_SDP::set_new_block_mapping(const Polynomial_Matrix_Program &pmp,
                                       const Pmp2sdp_Parameters &parameters)
{
  const auto &inputs = pmp.sources;
  new_to_old.clear();
  std::set<fs::path> seen;
  for(const auto &[input, count] : inputs)
    {
      SDPB_ASSERT(seen.insert(input).second,
                  "--reuseSdp: input file listed more than once: ", input);
      const auto &old_blocks = old_blocks_by_input.at(input);
      if(old_blocks.empty())
        {
          new_to_old.resize(new_to_old.size() + count);
          continue;
        }
      SDPB_ASSERT_EQUAL(old_blocks.size(), count, SDPB_DEBUG_STRING(input));
      new_to_old.insert(new_to_old.end(), old_blocks.begin(),
                        old_blocks.end());
    }
  for(const auto &[input, blocks] : old_blocks_by_input)
    SDPB_ASSERT(!blocks.empty() || seen.count(input),
                "--replaceInput: not an input of the new program: ", input);
  SDPB_ASSERT_EQUAL(new_to_old.size(), pmp.num_matrices);
  if(parameters.encoding_points == Encoding_Points_Rule::file)
    check_reused_encoding_points(*this, parameters.encoding_points_file,
                                 parameters.precision);
  if(parameters.is_printing())
    Output("Reusing ", num_reused_blocks(), " of ", pmp.num_matrices,
           " SDP blocks from ", old_sdp.string());
}

bool Reused_SDP::has_encoding_scaling_factors(const size_t index) const
{
  const auto &old = new_to_old.at(index);
  return old.has_value() && old_has_factors.at(old.value());
}

void Reused_SDP::complete_basis_change(Basis_Change &basis_change) const
{
  // --workingBasisFrom takes the old measure by index. Reordering its blocks
  // could attach one block's measure to another.
  for(size_t i = 0; i < new_to_old.size(); ++i)
    if(const auto &old = new_to_old[i]; old.has_value())
      {
        SDPB_ASSERT(old.value() == i,
                    "--reuseSdp: with a working basis, block ", old.value(),
                    " moved to ", i, ". List its file in --replaceInput.");
        basis_change.block_digits_lost.at(i)
          = old_block_digits_lost.at(old.value());
        basis_change.digits_lost = std::max(
          basis_change.digits_lost, basis_change.block_digits_lost.at(i));
      }
  if(mpi::Rank() == 0)
    {
      std::ostringstream os;
      write_normalization_json(os, basis_change.normalization,
                               basis_change.eliminated_component);
      const auto path = normalization_path(old_sdp / "frame");
      SDPB_ASSERT(os.str() == read_file(path),
                  "--reuseSdp: the original normalization differs from ",
                  path);
    }
}

size_t Reused_SDP::num_reused_blocks() const
{
  size_t result = 0;
  for(const auto &old_index : new_to_old)
    if(old_index.has_value())
      ++result;
  return result;
}

void Reused_SDP::check_normalization_and_objective(
  const std::string &normalization_hash,
  const std::optional<std::vector<BigFloat>> &normalization,
  const size_t eliminated_component, const size_t objective_length) const
{
  if(mpi::Rank() != 0)
    return;

  SDPB_ASSERT(
    normalization_hash == old_normalization_hash,
    "--reuseSdp: the normalization differs at conversion precision from ",
    old_sdp);
  // Also compare the text at the precision at which it is written.
  std::optional<std::string> old_text, new_text;
  if(const auto path = normalization_path(old_sdp); fs::exists(path))
    old_text = read_file(path);
  if(normalization.has_value())
    {
      std::ostringstream os;
      write_normalization_json(os, normalization.value(),
                               eliminated_component);
      new_text = os.str();
    }
  SDPB_ASSERT(old_text == new_text,
              "--reuseSdp: the normalization differs from the one in ",
              normalization_path(old_sdp),
              " (or was not found in the input files that were read)");

  const auto path = objectives_path(old_sdp);
  const auto document = read_json_document(path);
  SDPB_ASSERT(document.IsObject() && document.HasMember("b")
                && document["b"].IsArray(),
              "--reuseSdp: cannot read the objective from ", path);
  SDPB_ASSERT_EQUAL(
    static_cast<size_t>(document["b"].Size()), objective_length,
    "--reuseSdp: the objective has another length than in ", path);
}

std::string Reused_SDP::renumbered_pmp_info_entry(const size_t old_index,
                                                  const size_t new_index) const
{
  const auto &entry = pmp_info_entries.at(old_index);
  const size_t end = entry.find(',', index_prefix.size());
  SDPB_ASSERT(end != std::string::npos);
  return index_prefix + std::to_string(new_index) + entry.substr(end);
}

Encoding_Scale Reused_SDP::reused_encoding_scale() const
{
  SDPB_ASSERT(old_encoding_scale.has_value());
  const auto renumber = [this](const Block_Log2 &old_values) {
    const std::map<size_t, double> by_old_index(old_values.begin(),
                                                old_values.end());
    Block_Log2 result;
    for(size_t index = 0; index < new_to_old.size(); ++index)
      if(const auto &old_index = new_to_old[index]; old_index.has_value())
        if(const auto it = by_old_index.find(old_index.value());
           it != by_old_index.end())
          result.emplace_back(index, it->second);
    return result;
  };
  return {renumber(old_encoding_scale->encoded),
          renumber(old_encoding_scale->degree_0)};
}

void Reused_SDP::check_degree_0_exponents(const Encoding_Scale &new_scale) const
{
  for(const auto &[index, value] : reused_encoding_scale().degree_0)
    SDPB_ASSERT_EQUAL(
      new_scale.degree_0_exponent(value),
      old_encoding_scale->degree_0_exponent(value), "--reuseSdp: block ",
      index,
      " has degree 0, and its scale would differ from the old SDP: "
      "the median of the other blocks moved from 2^",
      old_encoding_scale->median_log2(), " to 2^", new_scale.median_log2(),
      ". Name its file in --replaceInput, or write the SDP without "
      "--reuseSdp.");
}

void Reused_SDP::copy_initial_scale_log2(
  std::vector<int64_t> &initial_scale_log2) const
{
  SDPB_ASSERT_EQUAL(initial_scale_log2.size(), new_to_old.size());
  for(size_t index = 0; index < new_to_old.size(); ++index)
    if(const auto &old_index = new_to_old[index]; old_index.has_value())
      {
        SDPB_ASSERT(old_index.value() < old_initial_scale_log2.size(),
                    "--reuseSdp: no initial_scale_log2 for block ",
                    old_index.value(), " in ", control_path(old_sdp));
        initial_scale_log2[index] = old_initial_scale_log2[old_index.value()];
      }
}
}

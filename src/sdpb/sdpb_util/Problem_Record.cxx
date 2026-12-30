#include "Problem_Record.hxx"

#include "assert.hxx"
#include "json/Json_Writer.hxx"
#include "json/read_json_document.hxx"

#include <algorithm>
#include <sstream>

namespace Sdpb
{
namespace
{
constexpr int record_version = 1;
using Block = Problem_Record::Block;

// T: a type that rapidjson has, with const char * for a string
template <class T> T get(const rapidjson::Value &object, const char *key)
{
  SDPB_ASSERT(object.IsObject() && object.HasMember(key)
                && object[key].Is<T>(),
              "Missing or invalid \"", key, "\" in the record of the problem");
  return object[key].Get<T>();
}

Block read_block(const rapidjson::Value &object)
{
  Block block;
  if(object.HasMember("label"))
    {
      block.label = get<const char *>(object, "label");
      SDPB_ASSERT(block.label.size() == object["label"].GetStringLength(),
                  "a null character in the matrix's label");
    }
  block.file = get<const char *>(object, "file");
  block.position = get<uint64_t>(object, "position");
  block.dim = get<uint64_t>(object, "dim");
  block.num_points = get<uint64_t>(object, "num_points");
  SDPB_ASSERT(get<int64_t>(object, "scale_log2") == 0
              && std::string(get<const char *>(object, "start_measure")).empty(),
              "Unsupported block scale");
  return block;
}

void write_block(Json_Writer &writer, const Block &block)
{
  writer.StartObject();
  if(!block.label.empty())
    {
      writer.Key("label");
      SDPB_ASSERT(block.label.find('\0') == std::string::npos,
                  "a null character in the matrix's label");
      writer.String(block.label.c_str(), block.label.size());
    }
  writer.Key("file");
  writer.String(block.file.c_str());
  writer.Key("position");
  writer.Uint64(block.position);
  writer.Key("dim");
  writer.Uint64(block.dim);
  writer.Key("num_points");
  writer.Uint64(block.num_points);
  writer.Key("scale_log2");
  writer.Int64(0);
  writer.Key("start_measure");
  writer.String("");
  writer.EndObject();
}

// Several blocks can have the same label, but not the same position
std::string description(const Block &block)
{
  return BuildString(block.label, block.label.empty() ? "" : ", ", "matrix ",
                     block.position, " of ", block.file);
}

bool have_labels(const Block &a, const Block &b)
{
  return !a.label.empty() && !b.label.empty();
}

// If only the order of the matrices differs, the first block that has moved
std::optional<size_t> find_permuted_block(const std::vector<Block> &state,
                                          const std::vector<Block> &sdp)
{
  std::vector<std::string> a, b;
  for(const auto &block : state)
    a.push_back(description(block));
  for(const auto &block : sdp)
    b.push_back(description(block));
  const size_t first
    = std::mismatch(a.begin(), a.end(), b.begin()).first - a.begin();
  std::sort(a.begin(), a.end());
  std::sort(b.begin(), b.end());
  if(a != b || first == a.size())
    return std::nullopt;
  return first;
}
}

std::string to_json(const Problem_Record &record)
{
  std::ostringstream os;
  rapidjson::OStreamWrapper wrapper(os);
  Json_Writer writer(wrapper);
  writer.StartObject();
  writer.Key("version");
  writer.Int(record_version);
  writer.Key("sdp");
  writer.String(record.sdp.c_str());
  writer.Key("points");
  writer.String("samplePoints");
  writer.Key("frame");
  writer.String("");
  // -1: the program has no normalization
  writer.Key("eliminated");
  writer.Int64(record.eliminated.has_value()
                 ? static_cast<int64_t>(record.eliminated.value())
                 : -1);
  writer.Key("blocks");
  writer.StartArray();
  for(const auto &block : record.blocks)
    write_block(writer, block);
  writer.EndArray();
  writer.EndObject();
  SDPB_ASSERT(writer.IsComplete());
  return os.str();
}

std::optional<Problem_Record>
read_problem_record(const rapidjson::Value &object)
{
  if(!object.HasMember("problem") || object["problem"].IsNull())
    return std::nullopt;
  const auto &problem = object["problem"];
  const int file_version = get<int>(problem, "version");
  SDPB_ASSERT(file_version == record_version,
              "The record of the problem has another version");

  Problem_Record result;
  result.sdp = get<const char *>(problem, "sdp");
  SDPB_ASSERT(std::string(get<const char *>(problem, "points")) == "samplePoints"
              && std::string(get<const char *>(problem, "frame")).empty(),
              "Unsupported points or basis");
  if(const auto eliminated = get<int64_t>(problem, "eliminated");
     eliminated >= 0)
    result.eliminated = eliminated;
  SDPB_ASSERT(problem.HasMember("blocks") && problem["blocks"].IsArray(),
              "Missing \"blocks\" in the record of the problem");
  for(const auto &block : problem["blocks"].GetArray())
    result.blocks.push_back(read_block(block));
  return result;
}

std::optional<Problem_Record>
read_problem_record(const std::filesystem::path &json_file)
{
  const auto document = read_json_document(json_file);
  SDPB_ASSERT(document.IsObject(), "Cannot read ", json_file);
  return read_problem_record(document);
}

std::optional<std::string>
find_difference(const Problem_Record &state, const Problem_Record &sdp)
{
  const auto difference = [](const std::string &what, const auto &state_value,
                             const auto &sdp_value) {
    return BuildString(what, ": ", state_value, " in the state, ", sdp_value,
                       " in the SDP");
  };
  const auto component = [](const std::optional<size_t> &index) {
    return index.has_value() ? std::to_string(index.value()) : "none";
  };

  if(state.blocks.size() != sdp.blocks.size())
    return difference("number of blocks", state.blocks.size(),
                      sdp.blocks.size());
  for(size_t i = 0; i < sdp.blocks.size(); ++i)
    {
      const auto &a = state.blocks[i];
      const auto &b = sdp.blocks[i];
      const auto block = BuildString("block ", i, " (", description(b), "): ");
      if(have_labels(a, b) && a.label != b.label)
        return difference(BuildString("label of block ", i), a.label, b.label);
      if(a.dim != b.dim)
        return difference(block + "dimension", a.dim, b.dim);
      if(a.num_points != b.num_points)
        return difference(block + "number of points", a.num_points,
                          b.num_points);
    }
  if(const auto i = find_permuted_block(state.blocks, sdp.blocks))
    return difference(BuildString("order of the blocks: block ", *i),
                      description(state.blocks[*i]),
                      description(sdp.blocks[*i]));
  if(state.eliminated != sdp.eliminated)
    return difference("component that the normalization leaves out of y",
                      component(state.eliminated), component(sdp.eliminated));
  return std::nullopt;
}

bool has_other_files(const Problem_Record &state, const Problem_Record &sdp)
{
  // A label that no other block has tells which block it is, in any file
  const auto is_unique = [&](const std::string &label) {
    return !label.empty()
           && std::count_if(
                sdp.blocks.begin(), sdp.blocks.end(),
                [&](const Block &block) { return block.label == label; })
                == 1;
  };
  return !std::equal(state.blocks.begin(), state.blocks.end(),
                     sdp.blocks.begin(), sdp.blocks.end(),
                     [&](const Block &a, const Block &b) {
                       return (a.label == b.label && is_unique(b.label))
                              || description(a) == description(b);
                     });
}
}

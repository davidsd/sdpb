#include "Problem_Record.hxx"

#include "assert.hxx"
#include "json/Json_Writer.hxx"
#include "json/read_json_document.hxx"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace Sdpb
{
namespace
{
// Older solvers must refuse a record with intervals. Keep the original
// version for programs on the half-line.
constexpr int half_line_version = 1, interval_version = 2;

int version(const Problem_Record &record)
{
  for(const auto &block : record.blocks)
    if(block.domain)
      return interval_version;
  return half_line_version;
}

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
  if(object.HasMember("domain"))
    block.domain = get<const char *>(object, "domain");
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
  block.scale_log2 = get<int64_t>(object, "scale_log2");
  block.start_measure_hash = get<const char *>(object, "start_measure");
  return block;
}

void write_block(Json_Writer &writer, const Block &block)
{
  writer.StartObject();
  if(block.domain)
    {
      writer.Key("domain");
      writer.String(block.domain->c_str());
    }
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
  writer.Int64(block.scale_log2);
  writer.Key("start_measure");
  writer.String(block.start_measure_hash.c_str());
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

// FNV-1a with 64 bits. It is written to files, so it must not change.
// Stream the large matrix instead of keeping its text in memory.
std::string record_hash(std::istream &input)
{
  uint64_t result = 0xcbf29ce484222325;
  char buffer[16384];
  while(input)
    {
      input.read(buffer, sizeof(buffer));
      for(std::streamsize i = 0; i < input.gcount(); ++i)
        result
          = (result ^ static_cast<unsigned char>(buffer[i])) * 0x100000001b3;
    }
  SDPB_ASSERT(input.eof() && !input.bad(), "Error reading record data");
  std::ostringstream os;
  os << std::hex << std::setfill('0') << std::setw(16) << result;
  return os.str();
}

std::string hash_of_file(const std::filesystem::path &path)
{
  std::ifstream input(path, std::ios::binary);
  SDPB_ASSERT(input && input.peek() != std::char_traits<char>::eof(),
              "Cannot read ", path);
  return record_hash(input);
}

std::string to_json(const Problem_Record &record)
{
  std::ostringstream os;
  rapidjson::OStreamWrapper wrapper(os);
  Json_Writer writer(wrapper);
  writer.StartObject();
  writer.Key("version");
  writer.Int(version(record));
  writer.Key("sdp");
  writer.String(record.sdp.c_str());
  writer.Key("points");
  writer.String(record.points.c_str());
  writer.Key("frame");
  writer.String(record.working_basis_hash.c_str());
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
  SDPB_ASSERT(file_version == half_line_version
                || file_version == interval_version,
              "The record of the problem has another version");

  Problem_Record result;
  result.sdp = get<const char *>(problem, "sdp");
  result.points = get<const char *>(problem, "points");
  result.working_basis_hash = get<const char *>(problem, "frame");
  if(const auto eliminated = get<int64_t>(problem, "eliminated");
     eliminated >= 0)
    result.eliminated = eliminated;
  SDPB_ASSERT(problem.HasMember("blocks") && problem["blocks"].IsArray(),
              "Missing \"blocks\" in the record of the problem");
  for(const auto &block : problem["blocks"].GetArray())
    result.blocks.push_back(read_block(block));
  SDPB_ASSERT_EQUAL(file_version, version(result),
                    "Invalid domain in problem record");
  return result;
}

std::optional<Problem_Record>
read_problem_record(const std::filesystem::path &json_file)
{
  const auto document = read_json_document(json_file);
  SDPB_ASSERT(document.IsObject(), "Cannot read ", json_file);
  return read_problem_record(document);
}

std::optional<Problem_Record>
read_sdp_problem_record(const rapidjson::Value &control,
                        const std::filesystem::path &sdp)
{
  namespace fs = std::filesystem;
  SDPB_ASSERT(control.IsObject(), "Invalid control.json in ", sdp);
  const auto problem = read_problem_record(control);
  const bool has_basis = fs::is_directory(sdp) && fs::exists(sdp / "frame");
  // Older SDPs may have only the directory. Every available description
  // must agree before using the matrix or interpreting the solution.
  if(problem)
    SDPB_ASSERT(has_basis == !problem->working_basis_hash.empty(),
                "Working basis disagrees with problem.frame in ", sdp,
                "/control.json. Convert the SDP again.");
  if(control.HasMember("settings"))
    {
      const auto &settings = control["settings"];
      SDPB_ASSERT(settings.IsObject()
                    && settings.HasMember("working_basis_extra_precision")
                         == has_basis,
                  "Working basis disagrees with settings in ", sdp,
                  "/control.json. Convert the SDP again.");
    }
  return problem;
}

std::optional<std::string>
find_difference(const Problem_Record &state, const Problem_Record &sdp)
{
  const auto difference = [](const std::string &what, const auto &state_value,
                             const auto &sdp_value) {
    return BuildString(what, ": ", state_value, " in the state, ", sdp_value,
                       " in the SDP");
  };
  const auto value_or_none = [](const std::string &value) {
    return value.empty() ? std::string("none") : value;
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
      if(a.domain != b.domain)
        return difference(block + "domain", a.domain.value_or("half-line"),
                          b.domain.value_or("half-line"));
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
  if(state.points != sdp.points)
    return difference("rule for the points", state.points, sdp.points);
  if(state.working_basis_hash != sdp.working_basis_hash)
    {
      std::string advice;
      if(sdp.working_basis_hash.empty())
        advice
          = ". The checkpoint of a run in a working basis has its state in "
            "the original basis in the folder home/";
      else if(!state.working_basis_hash.empty())
        advice
          = ". To use the state, write the SDP in the state's working basis, "
            "with pmp2sdp --workingBasisFrom";
      return difference("working basis",
                        value_or_none(state.working_basis_hash),
                        value_or_none(sdp.working_basis_hash))
             + advice;
    }
  if(state.eliminated != sdp.eliminated)
    return difference("component that the normalization leaves out of y",
                      component(state.eliminated), component(sdp.eliminated))
           + ". For an older home export, convert the original input again "
             "with the same working basis, start from the parent working "
             "checkpoint and write to a new checkpoint directory.";
  for(size_t i = 0; i < sdp.blocks.size(); ++i)
    {
      const auto &a = state.blocks[i].start_measure_hash;
      const auto &b = sdp.blocks[i].start_measure_hash;
      if(a != b)
        return difference(BuildString("block ", i, " (",
                                      description(sdp.blocks[i]),
                                      "): start measure"),
                          value_or_none(a), value_or_none(b));
    }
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

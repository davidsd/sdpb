#include "read_objectives.hxx"
#include "sdpb/sdpb_util/Archive_Reader.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <fstream>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <filesystem>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
void read_objectives_stream(std::istream &objectives_stream,
                            BigFloat &objective_const,
                            Matrix &dual_objective_b)
{
  rapidjson::IStreamWrapper wrapper(objectives_stream);
  rapidjson::Document d;
  d.ParseStream(wrapper);
  objective_const = BigFloat(d["constant"].GetString());
  auto b(d["b"].GetArray());

  dual_objective_b = Matrix(b.Size(), 1);
  for(size_t row = 0; row < b.Size(); ++row)
    dual_objective_b.Set(row, 0, BigFloat(b[row].GetString()));
}
}

void read_objectives(const fs::path &sdp_path, BigFloat &objective_const,
                     Matrix &dual_objective_b, Timers &timers)
{
  Scoped_Timer timer(timers, "read_objectives");
  SDPB_ASSERT(fs::exists(sdp_path), "SDP path does not exist: ", sdp_path);

  const std::string objectives_name("objectives.json");
  if(fs::is_regular_file(sdp_path))
    {
      // TODO: This is going to reopen the zip file many, many
      // times.
      Archive_Reader reader(sdp_path);
      while(reader.next_entry())
        {
          if(objectives_name == archive_entry_pathname(reader.entry_ptr))
            {
              std::istream stream(&reader);
              read_objectives_stream(stream, objective_const,
                                     dual_objective_b);
              break;
            }
        }
      if(dual_objective_b.Height() == 0)
        {
          SDPB_RUNTIME_ERROR("Unable to read objective from input");
        }
    }
  else
    {
      auto objectives_path = sdp_path / objectives_name;
      std::ifstream objectives_stream(objectives_path);
      SDPB_ASSERT(objectives_stream.good(), "Failed to open ",
                  objectives_path);
      read_objectives_stream(objectives_stream, objective_const,
                             dual_objective_b);
    }
}
}

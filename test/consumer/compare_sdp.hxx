#pragma once

// For the consumer test's programs: compare an SDP with a reference

#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

namespace consumer_test
{
inline std::string read_file(const std::filesystem::path &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), {}};
}

// Number of files of `reference` that differ from those in `output`,
// except control.json and pmp_info.json (they hold the command and the
// input paths). program: for the messages.
inline int
compare(const std::string &program, const std::filesystem::path &output,
        const std::filesystem::path &reference)
{
  int differ = 0, compared = 0;
  for(const auto &entry : std::filesystem::directory_iterator(reference))
    {
      const auto name = entry.path().filename();
      if(name == "control.json" || name == "pmp_info.json")
        continue;
      ++compared;
      if(!std::filesystem::exists(output / name)
         || read_file(output / name) != read_file(entry.path()))
        {
          std::cerr << program << ": " << (output / name) << " differs from "
                    << entry.path() << "\n";
          ++differ;
        }
    }
  if(compared == 0)
    {
      std::cerr << program << ": no files to compare in " << reference << "\n";
      return 1;
    }
  return differ;
}
}

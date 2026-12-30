#pragma once

#include "Environment.hxx"

#include <memory>
#include <optional>
#include <string>

#include <unistd.h>

namespace Sdpb
{
// Reads the lines that another program sends one by one, while SIGTERM can end
// the program at any time (Sigterm_Handling::stop_solver). Process zero reads
// them, and all processes get them.
//
// The other program reads the answers from `output`. If it goes away, SIGTERM
// is raised, so that nothing is computed for nobody. A write to `output` then
// fails, but doesn't kill the process: SIGPIPE is ignored from now on.
class Line_Input
{
public:
  // Collective
  Line_Input(const Environment &env, int input, int output);
  ~Line_Input();

  // The next line, without its end. None at the end of the input and after
  // SIGTERM. Throws if the input ends inside a line. Collective.
  std::optional<std::string> next();
  // Whether SIGTERM was the reason for no line
  [[nodiscard]] bool stopped_by_sigterm() const;

private:
  class Reader_Watcher;

  const Environment &env;
  const int input;
  // What was read after the last line
  std::string pending;
  bool sigterm = false;
  std::unique_ptr<Reader_Watcher> watcher;

  std::optional<std::string> read_line();
};
}

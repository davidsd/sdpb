#include "Line_Input.hxx"

#include "rethrow_on_all_processes.hxx"

#include <array>
#include <cerrno>
#include <csignal>
#include <thread>

#include <poll.h>

namespace Sdpb
{
// A thread that sleeps until the reader of `output` goes away, or until the
// destructor closes the pipe `stop`. It makes no MPI calls.
class Line_Input::Reader_Watcher
{
public:
  explicit Reader_Watcher(const int output)
  {
    SDPB_ASSERT(pipe(stop.data()) == 0, "Cannot open a pipe");
    try
      {
        thread = std::thread([output, end = stop[0]] {
          // Without requested events, poll() waits for errors and hangups
          std::array<pollfd, 2> files{{{output, 0, 0}, {end, 0, 0}}};
          int count;
          do
            count = poll(files.data(), files.size(), -1);
          while(count < 0 && errno == EINTR);
          if(count < 0 || files[0].revents != 0)
            std::raise(SIGTERM);
        });
      }
    catch(...)
      {
        close(stop[1]);
        close(stop[0]);
        throw;
      }
  }
  ~Reader_Watcher()
  {
    close(stop[1]);
    thread.join();
    close(stop[0]);
  }

private:
  std::array<int, 2> stop{};
  std::thread thread;
};

Line_Input::Line_Input(const Environment &env, const int input,
                       const int output)
    : env(env), input(input)
{
  rethrow_on_all_processes("Watching the reader of the output", [&] {
    if(mpi::Rank() != 0)
      return;
    SDPB_ASSERT(std::signal(SIGPIPE, SIG_IGN) != SIG_ERR,
                "Cannot ignore SIGPIPE");
    watcher = std::make_unique<Reader_Watcher>(output);
  });
}

Line_Input::~Line_Input() = default;

std::optional<std::string> Line_Input::next()
{
  std::optional<std::string> line;
  rethrow_on_all_processes("Reading a line of the input", [&] {
    if(mpi::Rank() == 0)
      line = read_line();
  });
  mpi::Broadcast(sigterm, 0);
  bool has_line = line.has_value();
  mpi::Broadcast(has_line, 0);
  if(!has_line)
    return std::nullopt;
  std::string text = line.value_or("");
  mpi::Broadcast(text, 0);
  return text;
}

bool Line_Input::stopped_by_sigterm() const
{
  return sigterm;
}

std::optional<std::string> Line_Input::read_line()
{
  while(true)
    {
      sigterm = env.sigterm_received();
      if(sigterm)
        return std::nullopt;
      if(const auto end = pending.find('\n'); end != std::string::npos)
        {
          auto line = pending.substr(0, end);
          pending.erase(0, end + 1);
          return line;
        }

      // Wake up now and then: SIGTERM may arrive just before poll()
      constexpr int milliseconds = 250;
      pollfd file{input, POLLIN, 0};
      const int count = poll(&file, 1, milliseconds);
      if(count == 0 || (count < 0 && errno == EINTR))
        continue;
      SDPB_ASSERT(count > 0 && (file.revents & (POLLERR | POLLNVAL)) == 0,
                  "Cannot wait for the input");
      std::array<char, 4096> buffer;
      const auto size = read(input, buffer.data(), buffer.size());
      if(size < 0 && errno == EINTR)
        continue;
      SDPB_ASSERT(size >= 0, "Cannot read the input");
      if(size == 0)
        {
          SDPB_ASSERT(pending.empty(), "The input ends inside a line: ",
                      pending.substr(0, 100));
          return std::nullopt;
        }
      pending.append(buffer.data(), size);
    }
}
}

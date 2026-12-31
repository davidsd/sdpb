#include "sdpb/sdpb_util/Line_Input.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <array>
#include <chrono>
#include <csignal>
#include <string>
#include <thread>

#include <unistd.h>

namespace Sdpb
{
namespace
{
struct Pipe
{
  std::array<int, 2> ends{};
  Pipe() { REQUIRE(pipe(ends.data()) == 0); }
  ~Pipe()
  {
    close_end(0);
    close_end(1);
  }
  void write(const std::string &text) const
  {
    CHECK(::write(ends[1], text.data(), text.size()) == ssize_t(text.size()));
  }
  void close_end(const int i)
  {
    if(ends[i] >= 0)
      close(ends[i]);
    ends[i] = -1;
  }
};
}

// On any number of processes. Each has its own pipes, and only those of
// process zero are used.
TEST_CASE("Line_Input")
{
  const Environment env(0, nullptr, Sigterm_Handling::stop_solver);
  Pipe requests, answers;
  Line_Input input(env, requests.ends[0], answers.ends[1]);

  SECTION("lines in pieces")
  {
    // More than one read()
    const std::string long_line(10000, 'x');
    requests.write("first\n\nsec");
    CHECK(input.next() == "first");
    CHECK(input.next() == "");
    requests.write("ond\n" + long_line + "\nlast\n");
    requests.close_end(1);
    CHECK(input.next() == "second");
    CHECK(input.next() == long_line);
    CHECK(input.next() == "last");
    CHECK(!input.next().has_value());
    CHECK(!input.stopped_by_sigterm());
  }

  SECTION("the input ends inside a line")
  {
    requests.write("first\nsec");
    requests.close_end(1);
    CHECK(input.next() == "first");
    CHECK_THROWS_WITH(
      input.next(),
      Catch::Matchers::ContainsSubstring("ends inside a line: sec"));
  }

  SECTION("SIGTERM while it waits")
  {
    std::thread sender([] {
      std::this_thread::sleep_for(std::chrono::milliseconds(100));
      if(mpi::Rank() == 0)
        std::raise(SIGTERM);
    });
    CHECK(!input.next().has_value());
    CHECK(input.stopped_by_sigterm());
    sender.join();
  }

  SECTION("nobody reads the answers")
  {
    requests.write("first\n");
    CHECK(input.next() == "first");
    answers.close_end(0);
    CHECK(!input.next().has_value());
    CHECK(input.stopped_by_sigterm());
  }
}
}

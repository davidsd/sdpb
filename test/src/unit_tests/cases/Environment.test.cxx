#include "sdpb/sdpb_util/Environment.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <csignal>

namespace Sdpb
{
namespace
{
using Handler = void (*)(int);

Handler sigterm_handler()
{
  struct sigaction action
  {};
  REQUIRE(sigaction(SIGTERM, nullptr, &action) == 0);
  return action.sa_handler;
}

volatile std::sig_atomic_t handler_calls = 0;
void count_calls(int)
{
  handler_calls = handler_calls + 1;
}
void count_calls_with_info(int, siginfo_t *, void *)
{
  handler_calls = handler_calls + 1;
}
}

TEST_CASE("Environment_sigterm")
{
  INFO("Only an Environment with stop_solver changes what SIGTERM does.");
  // Catch2 has its own handler while a test runs
  const auto catch_handler = sigterm_handler();
  REQUIRE(std::signal(SIGTERM, count_calls) != SIG_ERR);
  handler_calls = 0;

  {
    const Environment env(0, nullptr);
    CHECK(sigterm_handler() == count_calls);
  }
  {
    const Environment env(0, nullptr, Sigterm_Handling::stop_solver);
    CHECK(!env.sigterm_received());
    REQUIRE(sigterm_handler() != count_calls);
    REQUIRE(sigterm_handler() != SIG_DFL);
    std::raise(SIGTERM);
    CHECK(env.sigterm_received());
    CHECK(handler_calls == 0);
  }
  CHECK(sigterm_handler() == count_calls);
  CHECK(!Test_Util::environment().sigterm_received());

  {
    INFO("An inner Environment doesn't take the signal from an outer one.");
    const Environment outer(0, nullptr, Sigterm_Handling::stop_solver);
    {
      const Environment inner(0, nullptr);
      std::raise(SIGTERM);
      CHECK(!inner.sigterm_received());
      CHECK(outer.sigterm_received());
    }
    {
      const Environment inner(0, nullptr, Sigterm_Handling::stop_solver);
      CHECK(inner.sigterm_received());
    }
    CHECK(outer.sigterm_received());
  }
  CHECK(sigterm_handler() == count_calls);
  {
    const Environment env(0, nullptr, Sigterm_Handling::stop_solver);
    CHECK(!env.sigterm_received());
  }

  {
    INFO("The flags and the mask of the earlier handler are restored too.");
    struct sigaction action
    {};
    action.sa_sigaction = count_calls_with_info;
    action.sa_flags = SA_SIGINFO;
    sigemptyset(&action.sa_mask);
    sigaddset(&action.sa_mask, SIGUSR1);
    REQUIRE(sigaction(SIGTERM, &action, nullptr) == 0);
    {
      const Environment env(0, nullptr, Sigterm_Handling::stop_solver);
    }
    struct sigaction restored
    {};
    REQUIRE(sigaction(SIGTERM, nullptr, &restored) == 0);
    CHECK(restored.sa_sigaction == count_calls_with_info);
    CHECK((restored.sa_flags & SA_SIGINFO) != 0);
    CHECK(sigismember(&restored.sa_mask, SIGUSR1) == 1);
  }

  std::signal(SIGTERM, catch_handler);
}
}

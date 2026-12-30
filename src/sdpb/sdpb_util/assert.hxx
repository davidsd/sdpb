#pragma once

#include "sdpb/sdpb_util/BuildString.hxx"

#include <boost/stacktrace.hpp>

#include <exception>

// Throw exception with source code location, message and stacktrace.
// NB: ideally, stacktrace should contain source code location for each frame,
// but that depends on Boost.Stacktrace configuration.
// Thus, we print location explicitly.
#define SDPB_THROW(exception_type, ...)                                       \
  do                                                                          \
    {                                                                         \
      throw exception_type(::Sdpb::BuildString(                               \
        "in ", __FUNCTION__, "() at ", __FILE__, ":", __LINE__, ": \n  ",     \
        __VA_ARGS__, "\nStacktrace:\n", boost::stacktrace::stacktrace()));    \
  } while(false)

#define SDPB_RUNTIME_ERROR(...) SDPB_THROW(std::runtime_error, __VA_ARGS__)

#define SDPB_LOGIC_ERROR(...) SDPB_THROW(std::logic_error, __VA_ARGS__)

#define SDPB_ASSERT(condition, ...)                                           \
  do                                                                          \
    {                                                                         \
      if(!(condition))                                                        \
        /* ::Sdpb::BuildString() is necessary in case of empty __VA_ARGS__ */ \
        SDPB_RUNTIME_ERROR("Assertion '", #condition, "' failed:\n    ",      \
                           ::Sdpb::BuildString(__VA_ARGS__));                 \
  } while(false)

// Example:
// int x = 1;
// auto s = SDPB_DEBUG_STRING(x+x) // s = " x+x=='2' "
// Leading and trailing whitespaces added for convenience
// in cases like SDPB_ASSERT(false, "message", SDPB_DEBUG_STRING(a), SDPB_DEBUG_STRING(b))
#define SDPB_DEBUG_STRING(expr)                                               \
  ::Sdpb::BuildString(" ", #expr, "='", expr, "' ")

// Example:
// int x = 1;
// int y = 2;
// SDPB_ASSERT_EQUAL(x,y) // Assertion 'x == y' failed: x='1' x='2'
#define SDPB_ASSERT_EQUAL(a, b, ...)                                          \
  SDPB_ASSERT((a) == (b), SDPB_DEBUG_STRING(a), "\n    ",                     \
              SDPB_DEBUG_STRING(b), "\n    ",                                 \
              ::Sdpb::BuildString(__VA_ARGS__))

#define SDPB_PRINT_WARNING(...)                                               \
  std::cerr << ::Sdpb::BuildString("Warning: ", __VA_ARGS__, "\n")

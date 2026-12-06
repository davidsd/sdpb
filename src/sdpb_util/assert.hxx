#pragma once

#include <El.hpp>

#include <boost/stacktrace.hpp>

#include <exception>
#include <string>
#include <utility>

// The stacktrace of THROW's exceptions is captured when they are thrown
// (frame addresses only: microseconds) and turned into text only when what()
// is first called. Symbolizing is slow: with Boost.Stacktrace's addr2line
// backend it starts two addr2line processes per frame, each ~1 s and ~0.5 GB
// on sdpb's binary, so ~30 s for a 30-frame stack (a failed
// multimodular Cholesky took 27-43 s, almost all of it here, before the
// precision fallback could start). An exception that is caught and handled
// without reading what() costs nothing more; one that reaches the user
// prints exactly as before.
class Traced_Error
{
public:
  virtual ~Traced_Error() = default;
  // The message (with the source location) without the stacktrace
  virtual const char *message() const noexcept = 0;
};

template <class Base> class Traced_Exception : public Base, public Traced_Error
{
  boost::stacktrace::stacktrace trace;
  // message + stacktrace, built by the first what()
  mutable std::string text;
  mutable bool formatted = false;

public:
  Traced_Exception(const std::string &message,
                   boost::stacktrace::stacktrace trace)
      : Base(message), trace(std::move(trace))
  {}
  const char *message() const noexcept override { return Base::what(); }
  const char *what() const noexcept override
  {
    if(!formatted)
      {
        try
          {
            text = El::BuildString(Base::what(), "\nStacktrace:\n", trace);
          }
        catch(...)
          {
            return Base::what();
          }
        formatted = true;
      }
    return text.c_str();
  }
};

// e.what() without THROW's stacktrace, so without symbolizing it: for a
// message that is carried into another exception or a report
inline std::string exception_message(const std::exception &e)
{
  if(const auto *traced = dynamic_cast<const Traced_Error *>(&e))
    return traced->message();
  return e.what();
}

// Throw exception with source code location, message and stacktrace.
// NB: ideally, stacktrace should contain source code location for each frame,
// but that depends on Boost.Stacktrace configuration.
// Thus, we print location explicitly.
#define THROW(exception_type, ...)                                            \
  do                                                                          \
    {                                                                         \
      throw Traced_Exception<exception_type>(                                 \
        El::BuildString("in ", __FUNCTION__, "() at ", __FILE__, ":",         \
                        __LINE__, ": \n  ", __VA_ARGS__),                     \
        boost::stacktrace::stacktrace());                                     \
  } while(false)

#define RUNTIME_ERROR(...) THROW(std::runtime_error, __VA_ARGS__)

#define LOGIC_ERROR(...) THROW(std::logic_error, __VA_ARGS__)

#define ASSERT(condition, ...)                                                \
  do                                                                          \
    {                                                                         \
      if(!(condition))                                                        \
        /* El::BuildString() is necessary in case of empty __VA_ARGS__ */     \
        RUNTIME_ERROR("Assertion '", #condition, "' failed:\n    ",           \
                      El::BuildString(__VA_ARGS__));                          \
  } while(false)

// Example:
// int x = 1;
// auto s = DEBUG_STRING(x+x) // s = " x+x=='2' "
// Leading and trailing whitespaces added for convenience
// in cases like ASSERT(false, "message", DEBUG_STRING(a), DEBUG_STRING(b))
#define DEBUG_STRING(expr) El::BuildString(" ", #expr, "='", expr, "' ")

// Example:
// int x = 1;
// int y = 2;
// ASSERT_EQUAL(x,y) // Assertion 'x == y' failed: x='1' x='2'
#define ASSERT_EQUAL(a, b, ...)                                               \
  ASSERT((a) == (b), DEBUG_STRING(a), "\n    ", DEBUG_STRING(b), "\n    ",    \
         El::BuildString(__VA_ARGS__))

#define PRINT_WARNING(...)                                                    \
  std::cerr << El::BuildString("Warning: ", __VA_ARGS__, "\n")

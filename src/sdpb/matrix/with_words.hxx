#pragma once

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb_words.hxx"

#include <cstdint>
#include <type_traits>

namespace Sdpb
{
// The most words that a kernel can have, see CMakeLists.txt in this folder: the
// extra words of the largest Cholesky factors must fit Residue_Basis.
constexpr int max_words = 28;
constexpr int max_precision = 64 * (max_words - 1);

// A custom build may contain only a subset of the kernel widths.
constexpr int largest_compiled_precision()
{
  int largest = 0;
#define SDPB_COUNT(L) largest = largest < L ? L : largest;
  SDPB_FOR_EACH_WORDS(SDPB_COUNT)
#undef SDPB_COUNT
  return 64 * (largest - 1);
}

// Words of 64 bits for a precision in bits, as GMP has them: the first word may
// be almost empty
inline int words_for_precision(const int64_t precision)
{
  SDPB_ASSERT(precision > 0, SDPB_DEBUG_STRING(precision));
  if(precision > max_precision)
    SDPB_RUNTIME_ERROR("precision=", precision,
                       " is more than sdpb can compute with. Use at most ",
                       max_precision,
                       " bits, or SDPB 3.1.0, which has no such limit.");
  const auto needed = 1 + (precision - 1) / 64 + 1;
#define SDPB_TRY(L)                                                           \
  if(needed <= L)                                                             \
    return L;
  SDPB_FOR_EACH_WORDS(SDPB_TRY)
#undef SDPB_TRY
  SDPB_RUNTIME_ERROR("precision=", precision,
                     " is larger than this build of SDPB has kernels for. "
                     "Add ",
                     needed, " to SDPB_WORDS in CMake.");
}

// body(std::integral_constant<int, L>()) for L = words
template <class Body> auto with_words(const int words, const Body &body)
{
  switch(words)
    {
#define SDPB_CASE(L)                                                          \
  case L: return body(std::integral_constant<int, L>());
      SDPB_FOR_EACH_WORDS(SDPB_CASE)
#undef SDPB_CASE
    default: SDPB_RUNTIME_ERROR("no kernels for ", words, " words");
    }
}
}

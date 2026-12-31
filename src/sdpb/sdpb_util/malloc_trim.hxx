#pragma once

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace Sdpb
{
// Ask glibc to release free pages on this process. A zero return means
// there was nothing to release. Other allocators need no action here.
inline void malloc_trim()
{
#if defined(__GLIBC__)
  (void)::malloc_trim(0);
#endif
}
}

#pragma once

#include "sdpb/sdpb_util/Environment.hxx"

namespace Sdpb::Test_Util
{
// The unit tests' environment, made in main()
const Environment &environment();

// Skips a test that adds up Q on several ranks: each needs two processors.
// Call it outside of REQUIRE() and CHECK(), which take a skip for a failure.
void skip_without_two_processors_per_rank();
}

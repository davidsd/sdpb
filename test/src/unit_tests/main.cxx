#include "sdpb/sdpb_elemental/Elemental_Environment.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <El.hpp>
#include <iostream>
#include <sstream>
#include "test_util/diff.hxx"
#include "unit_tests/util/environment.hxx"

#ifndef CATCH_AMALGAMATED_CUSTOM_MAIN
#error "To override main, pass '-D CATCH_AMALGAMATED_CUSTOM_MAIN' to compiler"
#endif

using namespace Sdpb;

namespace
{
const Environment *unit_test_environment = nullptr;
}

const Environment &Test_Util::environment()
{
  return *unit_test_environment;
}

void Test_Util::skip_without_two_processors_per_rank()
{
  if(mpi::Size() > 1
     && mpi::AllReduce(environment().num_threads(), mpi::MIN,
                       mpi::COMM_WORLD)
          < 2)
    SKIP("Q needs two processors for each of several ranks");
}

int main(int argc, char *argv[])
{
  Elemental_Environment env(argc, argv);
  unit_test_environment = &env;
  Elemental_Environment::set_precision(768);
  Test_Util::REQUIRE_Equal::diff_precision = El::gmp::Precision();

  int rank = El::mpi::Rank();

  int result;
  std::stringstream ss;

  if(rank == 0)
    {
      El::Output("MPI Rank ", rank);
      result = Catch::Session().run(argc, argv);
    }
  else
    {
      // redirect cout to string stream
      auto cout_buf = std::cout.rdbuf(ss.rdbuf());
      // run
      result = Catch::Session().run(argc, argv);
      // restore cout buffer
      std::cout.rdbuf(cout_buf);
    }

  // We've printed output from master rank,
  // Now let's print from all other ranks that failed.
  for(int i = 1; i < El::mpi::Size(); ++i)
    {
      // Ensure rank printing order with barrier.
      // TODO sometimes output is still shuffled.
      // Better write to file and then print all from rank 0?
      El::mpi::Barrier();
      if(i == rank)
        {
          if(result != 0)
            {
              El::Output("MPI Rank ", rank);
              El::Output(ss.str());
            }
        }
    }
  return result;
}

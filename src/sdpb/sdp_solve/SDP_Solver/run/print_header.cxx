#include "print_iteration.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"

#include <iostream>

namespace Sdpb
{
void print_header(const Verbosity &verbosity, Primal_Errors errors)
{
  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      std::cout
        << "\n"
        << "          time    mu     P-obj       D-obj      gap     "
           "    P-err   "
        << (errors == Primal_Errors::matrix ? "" : "    p-err   ")
        << "    D-err      P-step   D-step   beta\n"
        << (errors == Primal_Errors::matrix ? "" : "------------")
        << "--------------------------------------------"
           "-------------------------------------------------------------\n";
    }
}
}

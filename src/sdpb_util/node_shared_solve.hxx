#pragma once

// Switches for the node-shared Schur block solve
// (sdp_solve/SDP_Solver/run/multimodular/Trsm_Pool.hxx), off by default.
// They are read deep inside compute_Q() and the syrk's residues, which do not
// see Solver_Parameters, so sdpb's main copies them here once, before the SDP
// is read (in sdpb the solve is the behaviour; the test hook
// no_shared_block_solve turns it off). Other programs leave them off.
//
// Its chunk sizes, which change no result, are test hooks (test_hooks.hxx:
// trsm_pool_chunk, trsm_pool_residue_chunk).

namespace node_shared_solve
{
  struct Flags
  {
    // shared_block_solve: the L^-1 B solves of the Schur blocks on grids of
    // several ranks are shared among all ranks of the node (with
    // multimodular_trsm)
    // (with batch_residues, the syrk's residues of those blocks are then
    // also computed from the node window by any rank of the node)
    bool shared_block_solve = false;
  };

  inline Flags &flags()
  {
    static Flags f;
    return f;
  }
}

#pragma once

// The BLAS jobs of a node are taken from one counter in node-shared
// memory, largest first, by whichever rank is free, instead of each rank
// running the jobs the static schedule (LPT on modelled costs) gave it. The
// model's error left the node's ranks waiting at the output window's fence
// (on a large Ising problem: 0.40 s of a 19.9 s row, the busiest rank 1.16x
// the mean).
//
// The result does not depend on which rank runs a job: each job writes its
// own tile of Q modulo one prime (the inner dimension is never split), and
// its sums are exact integers below 2^53. So Q is the same bit for bit.
//
// Protocol. Every rank of the communicator makes the same sequence of run()
// calls, and a node-wide synchronisation (the output window's fence)
// separates consecutive calls. A rank claims job i = fetch_add(counter, 1) -
// base until i >= num_jobs; every rank makes exactly one failing claim per
// call, so after the call the counter is base + num_jobs + (ranks), the next
// call's base, which every rank computes without communication. The counter
// is a seq_cst atomic on the shared memory (as Trsm_Pool's control records),
// in a window kept in one passive-target epoch for its whole life.

#include "sdpb_util/assert.hxx"

#include <El.hpp>
#include <boost/noncopyable.hpp>

#include <cstddef>

class Shared_Job_Counter : boost::noncopyable
{
public:
  // Collective over comm
  explicit Shared_Job_Counter(const El::mpi::Comm &comm)
      : comm_size(El::mpi::Size(comm))
  {
    const bool owner = El::mpi::Rank(comm) == 0;
    long *mine = nullptr;
    MPI_Win_allocate_shared(owner ? MPI_Aint(sizeof(long)) : MPI_Aint(0),
                            sizeof(long), MPI_INFO_NULL, comm.comm, &mine,
                            &win);
    MPI_Aint bytes = 0;
    int disp_unit = 0;
    MPI_Win_shared_query(win, 0, &bytes, &disp_unit, &counter);
    ASSERT(counter != nullptr && bytes >= MPI_Aint(sizeof(long)));
    MPI_Win_lock_all(MPI_MODE_NOCHECK, win);
    if(owner)
      __atomic_store_n(counter, 0L, __ATOMIC_SEQ_CST);
    MPI_Win_sync(win);
    MPI_Barrier(comm.comm);
    MPI_Win_sync(win);
  }
  // Collective over the constructor's comm
  ~Shared_Job_Counter()
  {
    MPI_Win_unlock_all(win);
    MPI_Win_free(&win);
  }

  // Runs job(i) for the indices i in [0, num_jobs) that this rank claims;
  // every index is claimed by exactly one rank of the communicator
  template <class F> void run(const size_t num_jobs, F &&job)
  {
    // all ranks have finished the previous call's claims (see Protocol)
    ASSERT(__atomic_load_n(counter, __ATOMIC_SEQ_CST) >= base,
           "Shared_Job_Counter: a rank skipped a call");
    for(;;)
      {
        const long i = __atomic_fetch_add(counter, 1L, __ATOMIC_SEQ_CST) - base;
        if(i >= long(num_jobs))
          break;
        job(size_t(i));
      }
    base += long(num_jobs) + comm_size;
  }

private:
  MPI_Win win = MPI_WIN_NULL;
  long *counter = nullptr;
  long base = 0;
  long comm_size;
};

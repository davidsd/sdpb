#pragma once

#include "sdpb_util/Shared_Window_Array.hxx"
#include "sdpb_util/assert.hxx"

#include <El.hpp>

#include <memory>

// count BigFloat values in MPI-3 shared memory, one record of 2 + limbs
// mp_limb_t each: _mp_size, _mp_exp, then the limbs, as in an mpf_t of
// precision El::gmp::Precision(). A rank writes a value through an mpf struct
// whose limb pointer points into the memory (view()), then stores its size
// and exponent with publish(). After Fence(), other ranks read it with
// view(). The memory may map at different addresses in different processes,
// so each rank makes its own structs.
//
// The memory is either the array's own window on comm (Shared_Window_Array),
// or part of a larger shared window that outlives the array (
// Trsm_Pool: `external`). Then Fence() is MPI_Win_sync on that window (if
// given), a barrier on comm, and MPI_Win_sync again: the writes are plain
// stores to shared memory, handed over to the other ranks of comm by it.
class Shared_BigFloat_Array
{
  std::unique_ptr<Shared_Window_Array<mp_limb_t>> window;
  mp_limb_t *base = nullptr;
  El::mpi::Comm sync_comm;
  MPI_Win sync_win = MPI_WIN_NULL;
  bool synchronize = true;
  int limbs; // mpf writes at most _mp_prec + 1 limbs
  size_t record;

public:
  static int value_limbs()
  {
    mpf_t probe;
    mpf_init2(probe, El::gmp::Precision());
    const int result = probe->_mp_prec + 1;
    mpf_clear(probe);
    return result;
  }
  // limbs of one record
  static size_t record_limbs() { return 2 + value_limbs(); }

  // external == nullptr: its own window on comm. Otherwise external_win is
  // the window that holds it (in a passive-target epoch), or MPI_WIN_NULL
  Shared_BigFloat_Array(const El::mpi::Comm &comm, const size_t count,
                        mp_limb_t *external = nullptr,
                        MPI_Win external_win = MPI_WIN_NULL)
      : sync_comm(comm),
        sync_win(external_win),
        limbs(value_limbs()),
        record(2 + limbs)
  {
    static_assert(sizeof(mp_limb_t) == sizeof(long)
                    && sizeof(mp_limb_t) >= sizeof(int),
                  "size and exponent are stored as limbs");
    if(external == nullptr)
      {
        window = std::make_unique<Shared_Window_Array<mp_limb_t>>(
          comm, count * record);
        base = window->data();
      }
    else
      base = external;
    if(El::mpi::Rank(comm) == 0)
      for(size_t index = 0; index < count; ++index)
        {
          base[index * record] = 0;
          base[index * record + 1] = 0;
        }
    Fence();
  }
  // A view of records that other code initializes and synchronizes
  struct Attach
  {};
  Shared_BigFloat_Array(Attach, mp_limb_t *external)
      : base(external),
        sync_comm(El::mpi::COMM_SELF),
        synchronize(false),
        limbs(value_limbs()),
        record(2 + limbs)
  {}

  // An mpf struct for the value at index: limbs in the window, size and
  // exponent as last published
  __mpf_struct view(const size_t index)
  {
    __mpf_struct v;
    v._mp_prec = limbs - 1;
    v._mp_size = static_cast<int>(static_cast<long>(base[index * record]));
    v._mp_exp = static_cast<long>(base[index * record + 1]);
    v._mp_d = &base[index * record + 2];
    return v;
  }
  // Store size and exponent of v, whose limbs are those of view(index)
  void publish(const size_t index, const __mpf_struct &v)
  {
    ASSERT(v._mp_d == &base[index * record + 2]);
    base[index * record] = static_cast<mp_limb_t>(long(v._mp_size));
    base[index * record + 1] = static_cast<mp_limb_t>(long(v._mp_exp));
  }
  void Fence() const
  {
    if(window)
      window->Fence();
    else if(synchronize)
      {
        if(sync_win != MPI_WIN_NULL)
          MPI_Win_sync(sync_win);
        El::mpi::Barrier(sync_comm);
        if(sync_win != MPI_WIN_NULL)
          MPI_Win_sync(sync_win);
      }
  }
};

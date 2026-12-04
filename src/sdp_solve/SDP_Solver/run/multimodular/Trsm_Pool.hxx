#pragma once

// The node-shared block solve (with the multimodular Trsm): the solve
// P = L^{-1} B of the Schur blocks that live on grids of several ranks,
// shared among all ranks of the node.
//
// Without it, a block on a grid of g ranks splits B's columns evenly over
// those g ranks (Multimodular_Block_Factor, solve_shared), and every other
// rank of the node, once done with its own blocks, waits for the slowest
// grid at the next global collective (normalize_P).
//
// With it, L (lower triangle) and B of each such block live in one
// node-wide shared-memory window that is allocated once and kept between
// iterations, with a small control record per block. A block's grid factors
// S as before, writes B, and opens the block. From then on any rank of the
// node claims chunks of B's columns (an atomic counter in the control
// record) and solves them in place with the shared L. A rank that has
// finished its own blocks helps the open blocks of its node until all of
// them are done. Each column is solved by exactly one rank, with the same
// kernel and the same Trsm variant as the unpooled solve, so P is the same
// bit for bit.
//
// Memory ordering. The window is in a passive-target epoch
// (MPI_Win_lock_all) for its whole life. Data written with plain stores is
// handed over in two ways: (1) inside a block's grid, by barrier(), which is
// MPI_Win_sync, MPI_Barrier, MPI_Win_sync (the MPI-3 shared-memory
// pattern); (2) between any ranks of the node, by the control record's
// counters, which are C++ seq_cst atomics on the shared memory (release on
// the writer's increment, acquire on the reader's load), with MPI_Win_sync
// next to them as well.
//
// With batch_residues the pool also computes the residues of P for Q's
// syrk: see "The residues of P" below.

#include "multimodular_blas.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <El.hpp>

#include <functional>
#include <map>
#include <memory>
#include <vector>

class Trsm_Pool
{
public:
  // A block whose solve is shared: global block index, Schur block size,
  // width of B, ranks of its grid
  struct Spec
  {
    size_t global_index;
    int n;
    int width;
    int grid_size;
    // the block's group on the node, and its position among the group's
    // blocks (for the residues, below)
    size_t group_index;
    int index_in_group;
    bool operator==(const Spec &other) const
    {
      return global_index == other.global_index && n == other.n
             && width == other.width && grid_size == other.grid_size
             && group_index == other.group_index
             && index_in_group == other.index_in_group;
    }
  };
  struct Slot
  {
    Spec spec;
    // offsets in the window, in limbs
    size_t control, L, B;
    // The Trsm variant of the block's unpooled solve (each rank of the grid
    // solving ~width / grid_size columns at once): the pooled solve uses
    // the same one, so that it gives the same P bit for bit
    bool left_looking;
    // left-looking: the residues of L's panels (Trsm_L_Residues), computed
    // once by the grid and used by every rank that solves columns
    bool L_cache;
    size_t L_row_exp, L_residues;
  };

  // The window's layout for these blocks at the current precision: the
  // slots, and the window's size in limbs (also for memory estimates)
  static size_t layout(const std::vector<Spec> &specs,
                       const Multimodular_Blas_Config &config,
                       bool use_L_cache, std::vector<Slot> *slots = nullptr);
  // Bytes of the node's window for these blocks with the environment's
  // settings, 0 if shared_block_solve is off or there are no such blocks
  static size_t window_bytes(const std::vector<Spec> &specs,
                             const Multimodular_Blas_Config &config);

  // Collective over node_comm (every rank of the node, with the same specs
  // and config)
  // group_heights: the Schur block sizes of every group of the node, in the
  // groups' block order
  Trsm_Pool(const El::mpi::Comm &node_comm, const std::vector<Spec> &specs,
            const Multimodular_Blas_Config &config,
            const std::vector<std::vector<int>> &group_heights);
  // Collective over node_comm
  ~Trsm_Pool();
  Trsm_Pool(const Trsm_Pool &) = delete;
  Trsm_Pool &operator=(const Trsm_Pool &) = delete;

  // Whether this pool was made for these blocks at the current precision
  [[nodiscard]] bool
  matches(const std::vector<Spec> &specs,
          const std::vector<std::vector<int>> &group_heights) const;
  // The pool made by the last get_trsm_pool(), or nullptr
  static Trsm_Pool *current();
  // nullptr if the block is not in the pool
  [[nodiscard]] const Slot *find(size_t global_index) const;
  // Records (Shared_BigFloat_Array layout) of the lower triangle of L,
  // n (n + 1) / 2 values, and of B, n x width values, column-major
  [[nodiscard]] mp_limb_t *L_memory(const Slot &slot);
  [[nodiscard]] mp_limb_t *B_memory(const Slot &slot);
  // The window, for MPI_Win_sync by users of its memory
  [[nodiscard]] MPI_Win win() const { return window_handle; }
  // MPI_Win_sync, MPI_Barrier(comm), MPI_Win_sync: plain stores made before
  // it by any rank of comm are visible after it to every rank of comm
  void barrier(const El::mpi::Comm &comm) const;

  // Every rank of the node, once per iteration, before any block work
  void begin_iteration() { ++epoch; }
  // The slot's grid: reset() by one rank before the grid's barrier() that
  // follows the last write of B, open() by the same rank after it.
  // reset() first closes the slot (its epoch is no longer the current one),
  // so that it never reads as open with counters of another iteration.
  void reset(const Slot &slot);
  void open(const Slot &slot);
  // The slot's grid, before that barrier: this rank's share (grid_rank of
  // grid_size) of the residues of L's panels. L: this rank's view of the
  // finished factor.
  void fill_L_residues(const Slot &slot, const El::Matrix<El::BigFloat> &L,
                       const Multimodular_Blas_Config &config, int grid_rank,
                       int grid_size);
  // Claim and solve chunks of columns of the slot until none is left.
  // L: this rank's view of the factor. Returns the number of columns solved.
  int work(const Slot &slot, const El::Matrix<El::BigFloat> &L,
           const Multimodular_Blas_Config &config);
  // Wait until all columns of the slot are solved
  void wait_done(const Slot &slot);
  // After this rank's own blocks: solve columns of the open slots of the
  // node, until all its slots are done
  void help(const Multimodular_Blas_Config &config, Timers &timers);

  // Columns solved by this rank as a helper since the pool was made
  long helped_columns = 0;

  // --- The residues of P for the syrk (with batch_residues) ---
  //
  // After the solve and normalize_P, the syrk converts P (normalized,
  // integer-valued) to residues, block by block: a block on a multi-rank
  // grid is first copied to [STAR,VR] and each rank converts its columns,
  // while the other ranks of the node wait at the residue window's fence.
  // Instead: the block's grid writes the normalized rows it needs into the
  // pool's B records (they are free after the solve), opens a residue task,
  // and any rank of the node converts chunks of its columns.
  //
  // A residue call (compute_block_residues) in pass `pass` of the syrk
  // takes, of each group's stacked blocks, the rows [pass x h, pass x h + h),
  // h = that group's height in the residue window (the input window is split
  // when it cannot hold all rows at once). The part of a pooled block in it
  // is its task: rows [row_begin, row_begin + height) of the block, written
  // at row residue_row_begin of the group's residue matrix. Every rank
  // computes this from the mapping.
  struct Residue_Task
  {
    bool active = false;
    int row_begin = 0, height = 0, residue_row_begin = 0;
  };
  // skip_rows: rows of the slot's group before this call's (pass x h);
  // target_height: h
  [[nodiscard]] Residue_Task
  residue_task(const Slot &slot, long skip_rows, long target_height) const;
  // Every rank of the node, once per residue call
  void begin_residue_call() { ++residue_call; }
  // The slot's grid: reset by one rank before the grid's barrier() that
  // follows the last write of the normalized rows, open by the same rank
  // after it (reset first closes the task, as reset() above)
  void reset_residues(const Slot &slot);
  void open_residues(const Slot &slot);
  // Every rank, after its own residues: convert chunks of columns of the
  // open tasks until all tasks of this call are done.
  // target_height(group) = rows of the group in the residue window;
  // piece(slot, task, c0, c1) converts columns [c0, c1) (of width).
  void help_residues(
    size_t pass, int width,
    const std::function<long(size_t group_index)> &target_height,
    const std::function<void(const Slot &, const Residue_Task &, int, int)>
      &piece);

private:
  std::vector<Spec> all_specs;
  std::vector<Slot> slots;
  std::map<size_t, size_t> slot_of_block;
  El::mpi::Comm node_comm;
  MPI_Win window_handle = MPI_WIN_NULL;
  mp_limb_t *window_data = nullptr;
  size_t window_limbs = 0;
  mp_bitcnt_t precision = 0;
  long epoch = 0;
  int chunk = 64;
  int base_size = 32;
  std::vector<std::vector<int>> all_group_heights;
  int residue_chunk = 32;
  long residue_call = 0;
  int node_rank = 0;

  void sync_memory() const;

  // A helper's view of a slot's factor: mpf structs pointing into the window
  struct Factor_View
  {
    El::BigFloat *structs = nullptr;
    mp_limb_t dummy[2] = {0, 0};
    El::Matrix<El::BigFloat> matrix;
    long epoch = -1;
    Factor_View() = default;
    Factor_View(const Factor_View &) = delete;
    Factor_View &operator=(const Factor_View &) = delete;
    ~Factor_View();
  };
  // One view at a time (the block being helped), dropped when help()
  // returns: a view touches a page per column of L even when only the
  // diagonal blocks are set, ~4 MB for a 945-row block, and a rank that kept
  // one per block would hold that for every block of the node.
  std::unique_ptr<Factor_View> current_view;
  size_t current_view_block = 0;
  const El::Matrix<El::BigFloat> &factor_view(const Slot &slot);
  long *control(const Slot &slot);
};

// The node's pool for this block mapping, or nullptr if shared_block_solve
// is off. Collective over node_comm when the pool is (re)made: call it from
// every rank at the same point. The pool is kept until the blocks, their
// grids or the precision change, or until free_trsm_pool().
Trsm_Pool *get_trsm_pool(const El::mpi::Comm &node_comm,
                         const std::vector<Trsm_Pool::Spec> &specs,
                         const Multimodular_Blas_Config &config,
                         const std::vector<std::vector<int>> &group_heights);
// Free the node's pool (its window must be freed before MPI_Finalize).
// Collective over the node's ranks; a no-op if there is none.
void free_trsm_pool();

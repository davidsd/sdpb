// See Trsm_Pool.hxx

#include "Trsm_Pool.hxx"

#include "Shared_BigFloat_Array.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/node_shared_solve.hxx"
#include "sdpb_util/test_hooks.hxx"

#include <chrono>
#include <cstdlib>
#include <optional>
#include <thread>

namespace
{
  // control record: 8 limbs (one cache line)
  constexpr size_t control_limbs = 8;
  enum Control : int
  {
    c_epoch = 0,
    c_next = 1,
    c_done = 2,
    c_res_call = 3,
    c_res_next = 4,
    c_res_done = 5
  };
  Trsm_Pool *current_pool = nullptr;

  inline long load(const long *p)
  {
    return __atomic_load_n(p, __ATOMIC_SEQ_CST);
  }
  inline void store(long *p, const long value)
  {
    __atomic_store_n(p, value, __ATOMIC_SEQ_CST);
  }
  inline void nap()
  {
    std::this_thread::sleep_for(std::chrono::microseconds(50));
  }
  // a test hook's integer value (test_hooks.hxx), or fallback without it
  int hook_int(const char *name, const int fallback, const int min_value)
  {
    const auto text = test_hooks::get(name);
    if(!text)
      return fallback;
    const int value = std::atoi(text->c_str());
    ASSERT(value >= min_value, "SDPB_TEST_HOOKS: ", name, "=", *text);
    return value;
  }
}

Trsm_Pool::Factor_View::~Factor_View()
{
  matrix.Empty();
  ::operator delete(structs);
}

Trsm_Pool *Trsm_Pool::current()
{
  return current_pool;
}

size_t Trsm_Pool::layout(const std::vector<Spec> &specs,
                         const Multimodular_Blas_Config &config,
                         const bool use_L_cache, std::vector<Slot> *slots)
{
  const size_t record = Shared_BigFloat_Array::record_limbs();
  size_t offset = 0;
  for(const auto &spec : specs)
    {
      Slot slot;
      slot.spec = spec;
      slot.control = offset;
      offset += control_limbs;
      slot.L = offset;
      offset += record * (size_t(spec.n) * (spec.n + 1) / 2);
      slot.B = offset;
      offset += record * size_t(spec.n) * spec.width;
      const int unpooled_width
        = (spec.width + spec.grid_size - 1) / spec.grid_size;
      slot.left_looking
        = config.left_looking
          && unpooled_width <= config.left_looking_max_ratio * spec.n;
      slot.L_cache = slot.left_looking && use_L_cache;
      slot.L_row_exp = slot.L_residues = 0;
      if(slot.L_cache)
        {
          slot.L_row_exp = offset;
          offset += spec.n;
          slot.L_residues = offset;
          // int32 residues, two per limb
          offset += (trsm_L_residues_count(spec.n, config) + 1) / 2;
        }
      // start every slot on a cache line
      offset = (offset + 7) / 8 * 8;
      if(slots != nullptr)
        slots->push_back(slot);
    }
  return offset;
}

size_t Trsm_Pool::window_bytes(const std::vector<Spec> &specs,
                               const Multimodular_Blas_Config &config)
{
  if(!node_shared_solve::flags().shared_block_solve || specs.empty())
    return 0;
  return sizeof(mp_limb_t) * layout(specs, config, true);
}

Trsm_Pool::Trsm_Pool(const El::mpi::Comm &node_comm,
                     const std::vector<Spec> &specs,
                     const Multimodular_Blas_Config &config,
                     const std::vector<std::vector<int>> &group_heights)
    : all_specs(specs),
      node_comm(node_comm),
      precision(El::gmp::Precision()),
      all_group_heights(group_heights),
      node_rank(El::mpi::Rank(node_comm))
{
  static_assert(sizeof(mp_limb_t) == sizeof(long), "controls are longs");
  residue_chunk = hook_int("trsm_pool_residue_chunk", 32, 1);
  chunk = hook_int("trsm_pool_chunk", 64, 1);
  base_size = std::max(1, config.base_size);
  window_limbs
    = std::max<size_t>(layout(specs, config, true, &slots), 1);
  for(size_t k = 0; k < slots.size(); ++k)
    slot_of_block.emplace(slots[k].spec.global_index, k);
  // All memory on the node's rank 0; every rank maps it
  mp_limb_t *local = nullptr;
  MPI_Win_allocate_shared(
    node_rank == 0 ? MPI_Aint(window_limbs * sizeof(mp_limb_t)) : 0,
    sizeof(mp_limb_t), MPI_INFO_NULL, node_comm.comm, &local,
    &window_handle);
  MPI_Aint size;
  int disp_unit;
  MPI_Win_shared_query(window_handle, 0, &size, &disp_unit, &window_data);
  ASSERT_EQUAL(size_t(size), window_limbs * sizeof(mp_limb_t));
  // One passive-target epoch for the window's life, so that MPI_Win_sync
  // is valid at every hand-over (see the header)
  MPI_Win_lock_all(MPI_MODE_NOCHECK, window_handle);
  if(node_rank == 0)
    for(const auto &slot : slots)
      {
        long *c = control(slot);
        store(&c[c_epoch], -1);
        store(&c[c_next], slot.spec.width);
        store(&c[c_done], slot.spec.width);
        store(&c[c_res_call], -1);
        store(&c[c_res_next], 0);
        store(&c[c_res_done], 0);
      }
  barrier(node_comm);
}

Trsm_Pool::~Trsm_Pool()
{
  current_view.reset();
  if(window_handle == MPI_WIN_NULL)
    return;
  // Not freed by free_trsm_pool() before MPI_Finalize (e.g. a static
  // destructor at exit): nothing can be done any more
  int finalized = 0;
  MPI_Finalized(&finalized);
  if(finalized)
    return;
  // As ~Shared_Window_Array: while an exception unwinds the stack, other
  // ranks may never get here, so the collective free is skipped (the
  // program is expected to exit)
  if(std::uncaught_exceptions() == 0 || El::mpi::Size(node_comm) == 1)
    {
      MPI_Win_unlock_all(window_handle);
      MPI_Win_free(&window_handle);
    }
}

bool Trsm_Pool::matches(const std::vector<Spec> &specs,
                        const std::vector<std::vector<int>> &group_heights) const
{
  return precision == El::gmp::Precision() && all_specs == specs
         && all_group_heights == group_heights;
}

void Trsm_Pool::sync_memory() const
{
  MPI_Win_sync(window_handle);
}

void Trsm_Pool::barrier(const El::mpi::Comm &comm) const
{
  sync_memory();
  El::mpi::Barrier(comm);
  sync_memory();
}

const Trsm_Pool::Slot *Trsm_Pool::find(const size_t global_index) const
{
  const auto it = slot_of_block.find(global_index);
  return it == slot_of_block.end() ? nullptr : &slots[it->second];
}

long *Trsm_Pool::control(const Slot &slot)
{
  return reinterpret_cast<long *>(window_data + slot.control);
}
mp_limb_t *Trsm_Pool::L_memory(const Slot &slot)
{
  return window_data + slot.L;
}
mp_limb_t *Trsm_Pool::B_memory(const Slot &slot)
{
  return window_data + slot.B;
}

void Trsm_Pool::reset(const Slot &slot)
{
  long *c = control(slot);
  store(&c[c_epoch], -1);
  store(&c[c_next], 0);
  store(&c[c_done], 0);
}
void Trsm_Pool::open(const Slot &slot)
{
  sync_memory();
  store(&control(slot)[c_epoch], epoch);
}
void Trsm_Pool::fill_L_residues(const Slot &slot,
                                const El::Matrix<El::BigFloat> &L,
                                const Multimodular_Blas_Config &config,
                                const int grid_rank, const int grid_size)
{
  if(!slot.L_cache)
    return;
  Trsm_L_Residues view;
  view.row_exp = reinterpret_cast<long *>(window_data + slot.L_row_exp);
  view.residues
    = reinterpret_cast<int32_t *>(window_data + slot.L_residues);
  compute_trsm_L_residues(L, config, 1 + grid_rank, grid_size, view);
}

int Trsm_Pool::work(const Slot &slot, const El::Matrix<El::BigFloat> &L,
                    const Multimodular_Blas_Config &config)
{
  long *c = control(slot);
  const int P = slot.spec.n, N = slot.spec.width;
  ASSERT_EQUAL(L.Height(), P);
  Shared_BigFloat_Array B(Shared_BigFloat_Array::Attach(), B_memory(slot));
  El::BigFloat *structs = nullptr;
  int solved = 0;
  // The Trsm variant of the unpooled solve (slot.left_looking). Each
  // column's result does not depend on the columns solved with it, only on
  // the variant, so the pooled solve gives the same P bit for bit.
  Multimodular_Blas_Config chunk_config = config;
  if(slot.left_looking)
    chunk_config.left_looking_max_ratio = 1e300;
  else
    chunk_config.left_looking = false;
  Trsm_L_Residues L_residues;
  if(slot.L_cache)
    {
      L_residues.row_exp
        = reinterpret_cast<long *>(window_data + slot.L_row_exp);
      L_residues.residues
        = reinterpret_cast<int32_t *>(window_data + slot.L_residues);
    }
  for(;;)
    {
      if(load(&c[c_next]) >= N)
        break;
      const long first = __atomic_fetch_add(&c[c_next], long(chunk),
                                            __ATOMIC_SEQ_CST);
      if(first >= N)
        break;
      const int w = std::min<long>(chunk, N - first);
      // B and L were handed over by the open epoch (acquire above)
      sync_memory();
      // mpf structs of these columns, pointing into the window (no
      // constructors: ~BigFloat must never run on them)
      if(structs == nullptr)
        structs = static_cast<El::BigFloat *>(
          ::operator new(sizeof(El::BigFloat) * size_t(P) * chunk));
      for(int jj = 0; jj < w; ++jj)
        for(int i = 0; i < P; ++i)
          *structs[i + size_t(jj) * P].gmp_float.get_mpf_t()
            = B.view(i + size_t(first + jj) * P);
      {
        El::Matrix<El::BigFloat> X;
        X.Attach(P, w, structs, P);
        Multimodular_Blas_Timings timings;
        if(slot.L_cache)
          multimodular_trsm_left_looking(L, X, chunk_config, timings,
                                         &L_residues);
        else
          multimodular_trsm_left_lower(L, X, chunk_config, timings);
      }
      for(int jj = 0; jj < w; ++jj)
        for(int i = 0; i < P; ++i)
          B.publish(i + size_t(first + jj) * P,
                    *structs[i + size_t(jj) * P].gmp_float.get_mpf_t());
      // release these columns to whoever reads them after c_done
      sync_memory();
      __atomic_fetch_add(&c[c_done], long(w), __ATOMIC_SEQ_CST);
      solved += w;
    }
  ::operator delete(structs);
  return solved;
}

void Trsm_Pool::wait_done(const Slot &slot)
{
  const long *c = control(slot);
  while(load(&c[c_done]) < slot.spec.width)
    nap();
  sync_memory();
}

const El::Matrix<El::BigFloat> &Trsm_Pool::factor_view(const Slot &slot)
{
  if(current_view && current_view_block != slot.spec.global_index)
    current_view.reset();
  current_view_block = slot.spec.global_index;
  auto &entry = current_view;
  const int n = slot.spec.n;
  Shared_BigFloat_Array L(Shared_BigFloat_Array::Attach(), L_memory(slot));
  // the index of Shared_Lower_Matrix (Multimodular_Block_Factor.cxx)
  const auto index = [n](const int i, const int j) {
    return size_t(j) * n - size_t(j) * (j - 1) / 2 + (i - j);
  };
  if(!entry)
    {
      entry = std::make_unique<Factor_View>();
      // no constructors: the structs point into the window
      entry->structs = static_cast<El::BigFloat *>(
        ::operator new(sizeof(El::BigFloat) * size_t(n) * n));
      if(!slot.L_cache)
        for(int j = 0; j < n; ++j)
          for(int i = 0; i < j; ++i)
            {
              __mpf_struct *s
                = entry->structs[i + size_t(j) * n].gmp_float.get_mpf_t();
              s->_mp_prec = 1;
              s->_mp_size = 0;
              s->_mp_exp = 0;
              s->_mp_d = entry->dummy;
            }
      entry->matrix.Attach(n, n, entry->structs, n);
    }
  if(entry->epoch != epoch)
    {
      if(slot.L_cache)
        {
          // With the shared residues of L's panels, the left-looking Trsm
          // reads only the lower triangles of L's diagonal blocks (its
          // substitutions): the other structs stay unset and their pages
          // untouched (a full view is 16 n^2 bytes per block and rank).
          for(int r0 = 0; r0 < n; r0 += base_size)
            {
              const int r1 = std::min(n, r0 + base_size);
              for(int j = r0; j < r1; ++j)
                for(int i = j; i < r1; ++i)
                  *entry->structs[i + size_t(j) * n].gmp_float.get_mpf_t()
                    = L.view(index(i, j));
            }
        }
      else
        for(int j = 0; j < n; ++j)
          for(int i = j; i < n; ++i)
            *entry->structs[i + size_t(j) * n].gmp_float.get_mpf_t()
              = L.view(index(i, j));
      entry->epoch = epoch;
    }
  return entry->matrix;
}

void Trsm_Pool::help(const Multimodular_Blas_Config &config, Timers &timers)
{
  const size_t num = slots.size();
  if(num == 0)
    return;
  Scoped_Timer timer(timers, "trsm_pool_help");
  // Two phases, timed apart: until the first chunk this rank can take (the
  // node's blocks are not open yet: their grids are still factoring), and
  // from then on (solving, and short waits between blocks)
  std::optional<Scoped_Timer> phase;
  phase.emplace(timers, "wait_open");
  bool started = false;
  const size_t start = size_t(node_rank) % num;
  for(;;)
    {
      bool all_done = true, worked = false;
      for(size_t k = 0; k < num; ++k)
        {
          const Slot &slot = slots[(start + k) % num];
          const long *c = control(slot);
          const bool is_open = load(&c[c_epoch]) == epoch;
          if(is_open && load(&c[c_done]) >= slot.spec.width)
            continue;
          all_done = false;
          if(!is_open || load(&c[c_next]) >= slot.spec.width)
            continue;
          if(!started)
            {
              started = true;
              phase.reset();
              phase.emplace(timers, "solve");
            }
          const int solved = work(slot, factor_view(slot), config);
          helped_columns += solved;
          worked = worked || solved > 0;
        }
      if(all_done)
        break;
      if(!worked)
        nap();
    }
  current_view.reset();
}

Trsm_Pool::Residue_Task
Trsm_Pool::residue_task(const Slot &slot, long skip_rows,
                        long target_height) const
{
  // as compute_block_residues() builds its block views
  Residue_Task task;
  const auto &heights = all_group_heights.at(slot.spec.group_index);
  int residue_row = 0;
  for(int b = 0; b < int(heights.size()) && target_height > 0; ++b)
    {
      const long height = heights[b];
      if(skip_rows >= height)
        {
          skip_rows -= height;
          continue;
        }
      const long row_begin = skip_rows;
      const long row_end = std::min(height, row_begin + target_height);
      if(b == slot.spec.index_in_group)
        {
          task.active = true;
          task.row_begin = row_begin;
          task.height = row_end - row_begin;
          task.residue_row_begin = residue_row;
          return task;
        }
      residue_row += row_end - row_begin;
      skip_rows = 0;
      target_height -= row_end - row_begin;
    }
  return task;
}

void Trsm_Pool::reset_residues(const Slot &slot)
{
  long *c = control(slot);
  store(&c[c_res_call], -1);
  store(&c[c_res_next], 0);
  store(&c[c_res_done], 0);
}
void Trsm_Pool::open_residues(const Slot &slot)
{
  sync_memory();
  store(&control(slot)[c_res_call], residue_call);
}

void Trsm_Pool::help_residues(
  const size_t pass, const int width,
  const std::function<long(size_t)> &target_height,
  const std::function<void(const Slot &, const Residue_Task &, int, int)>
    &piece)
{
  const size_t num = slots.size();
  if(num == 0)
    return;
  const size_t start = size_t(node_rank) % num;
  for(;;)
    {
      bool all_done = true, worked = false;
      for(size_t k = 0; k < num; ++k)
        {
          const Slot &slot = slots[(start + k) % num];
          // each group skips its own number of rows per pass
          const long height = target_height(slot.spec.group_index);
          const Residue_Task task
            = residue_task(slot, long(pass) * height, height);
          if(!task.active)
            continue;
          long *c = control(slot);
          const bool is_open = load(&c[c_res_call]) == residue_call;
          if(is_open && load(&c[c_res_done]) >= width)
            continue;
          all_done = false;
          if(!is_open)
            continue;
          for(;;)
            {
              if(load(&c[c_res_next]) >= width)
                break;
              const long first = __atomic_fetch_add(
                &c[c_res_next], long(residue_chunk), __ATOMIC_SEQ_CST);
              if(first >= width)
                break;
              const int w = std::min<long>(residue_chunk, width - first);
              sync_memory();
              piece(slot, task, int(first), int(first) + w);
              __atomic_fetch_add(&c[c_res_done], long(w), __ATOMIC_SEQ_CST);
              worked = true;
            }
        }
      if(all_done)
        break;
      if(!worked)
        nap();
    }
}

namespace
{
  // Kept until the mapping or the precision changes, or free_trsm_pool()
  std::unique_ptr<Trsm_Pool> &node_pool()
  {
    static std::unique_ptr<Trsm_Pool> pool;
    return pool;
  }
}

Trsm_Pool *get_trsm_pool(const El::mpi::Comm &node_comm,
                         const std::vector<Trsm_Pool::Spec> &specs,
                         const Multimodular_Blas_Config &config,
                         const std::vector<std::vector<int>> &group_heights)
{
  if(!node_shared_solve::flags().shared_block_solve)
    return nullptr;
  auto &pool = node_pool();
  if(pool == nullptr || !pool->matches(specs, group_heights))
    {
      current_pool = nullptr;
      pool.reset();
      pool = std::make_unique<Trsm_Pool>(node_comm, specs, config,
                                         group_heights);
    }
  current_pool = pool.get();
  return current_pool;
}

void free_trsm_pool()
{
  current_pool = nullptr;
  node_pool().reset();
}

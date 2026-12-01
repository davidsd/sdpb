#include "../BigInt_Shared_Memory_Syrk_Context.hxx"
#include "sdpb_util/bigint_shared_memory/fmpz/Fmpz_BigInt.hxx"
#include "sdpb_util/bigint_shared_memory/fmpz/residues.hxx"
#include "sdpb_util/assert.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Shared_BigFloat_Array.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Trsm_Pool.hxx"

#include <algorithm>
#include <type_traits>
#include <optional>

// compute residues and put them to shared window
// NB: input blocks should be BigInt matrix (normalized matrix, multiplied by 2^N)

namespace
{
  void copy_residues(double *dest, const double *source, size_t count)
  {
    std::copy_n(source, count, dest);
  }

  // --batchResidues: the residues of a
  // column's entries by Batch_Crt::residues (BLAS, the same doubles as
  // bigint_to_residues) instead of one FLINT multi-mod per entry.
  // Integers |x| < 2^(precision + 2) (normalized and shifted P).
  long batch_residue_bits()
  {
    return long(El::gmp::Precision()) + 2;
  }

  void compute_column_residues_elementwise(
    const El::DistMatrix<El::BigFloat> &block, size_t group_index,
    El::Int residue_row_begin, El::Int global_col, Fmpz_Comb &comb,
    Vertical_Block_Matrix_Residues_Window<Input_Residue> &block_residues_window,
    Batch_Crt *batch, const El::Int *row_perm)
  {
    if(!block.IsLocalCol(global_col))
      return;

    // Block submatrix for a given row range and a given column
    const auto block_column_submatrix
      = block(El::Range(0, block.Height()), global_col);
    ASSERT(block_column_submatrix.Viewing());

    // Residues of blocks on a current MPI group
    // modulo the first prime are written here
    auto &group_residues_matrix
      = block_residues_window.block_residues.at(0).at(group_index);

    // Part of shared memory window containing
    // residues of block_column_submatrix modulo the first prime number.
    const El::Range<El::Int> residue_I(residue_row_begin,
                                       residue_row_begin + block.Height());
    const El::Range<El::Int> residue_J(global_col);
    ASSERT(residue_I.beg < group_residues_matrix.Height(),
           DEBUG_STRING(residue_I.beg),
           DEBUG_STRING(group_residues_matrix.Height()));
    ASSERT(residue_I.end <= group_residues_matrix.Height());
    auto first_residue_column_submatrix
      = group_residues_matrix(residue_I, residue_J);
    ASSERT(first_residue_column_submatrix.Viewing());

    // Submatrix is single-column, thus index j is always 0.
    const int j = 0;
    const int jLoc = block_column_submatrix.LocalCol(j);
    if(batch != nullptr)
      {
        // --groupedSyrk (row_perm): the residues of exact zeros are never
        // read (a row's zero columns are outside its group's columns), so
        // they are neither computed nor written
        std::vector<int> rows;
        for(int iLoc = 0; iLoc < block_column_submatrix.LocalHeight(); ++iLoc)
          if(row_perm == nullptr
             || mpf_sgn(block_column_submatrix.GetLocalCRef(iLoc, jLoc)
                          .gmp_float.get_mpf_t())
                  != 0)
            rows.push_back(iLoc);
        const int n = rows.size();
        std::vector<const __mpf_struct *> x(n);
        for(int c = 0; c < n; ++c)
          x[c] = block_column_submatrix.GetLocalCRef(rows[c], jLoc)
                   .gmp_float.get_mpf_t();
        std::vector<double> r(size_t(n) * comb.num_primes);
        batch->residues(x.data(), n, batch_residue_bits(), r.data(), 1, n);
        // Write prime by prime: the local rows of one column modulo one
        // prime lie within a few pages of the window, while consecutive
        // primes are prime_stride apart (one page each). Same values as
        // the entry-by-entry order below.
        std::vector<Input_Residue *> dest(n);
        for(int c = 0; c < n; ++c)
          dest[c]
            = row_perm == nullptr
                ? first_residue_column_submatrix.Buffer(
                    block_column_submatrix.GlobalRow(rows[c]), j)
                : block_residues_window.residues.at(0).Buffer(
                    row_perm[residue_row_begin
                             + block_column_submatrix.GlobalRow(rows[c])],
                    global_col);
        for(size_t k = 0; k < comb.num_primes; ++k)
          {
            const size_t offset = k * block_residues_window.prime_stride;
            const double *rk = r.data() + size_t(n) * k;
            for(int iLoc = 0; iLoc < n; ++iLoc)
              dest[iLoc][offset] = rk[iLoc];
          }
        return;
      }
    Fmpz_BigInt bigint_value;
    for(int iLoc = 0; iLoc < block_column_submatrix.LocalHeight(); ++iLoc)
      {
        const int i = block_column_submatrix.GlobalRow(iLoc);
        if(row_perm != nullptr
           && mpf_sgn(block_column_submatrix.GetLocalCRef(iLoc, jLoc)
                        .gmp_float.get_mpf_t())
                == 0)
          continue;
        bigint_value.from_BigFloat(
          block_column_submatrix.GetLocalCRef(iLoc, jLoc));
        Input_Residue *data
          = row_perm == nullptr
              ? first_residue_column_submatrix.Buffer(i, j)
              : block_residues_window.residues.at(0).Buffer(
                  row_perm[residue_row_begin + i], global_col);
        bigint_to_residues(bigint_value, comb, data, block_residues_window.prime_stride);
      }
  }

  // Calculate residues for blocks with consecutive indices
  template <class BlockIterator>
  void compute_column_residues_for_consecutive_blocks(
    El::Int group_index, const BlockIterator &consecutive_blocks_begin,
    const BlockIterator &consecutive_blocks_end, El::Int residue_row_begin,
    El::Int global_col, Fmpz_Comb &comb,
    Vertical_Block_Matrix_Residues_Window<Input_Residue> &block_residues_window,
    std::vector<double> &column_residues_buffer_temp, Batch_Crt *batch,
    const El::Int *row_perm)
  {
    auto total_height = std::transform_reduce(
      consecutive_blocks_begin, consecutive_blocks_end, 0, std::plus{},
      [](auto &block) { return block.Height(); });
    // Stack blocks on top of each other,
    // calculate residues for each column locally and then copy them to the window.
    // This should reduce the number of shared memory access operations,
    // which can be ~10x slower than local memory access.

    size_t prime_stride = total_height;

    // (column residues for prime_1),(column residues for prime_2),... stored in a single array.
    column_residues_buffer_temp.resize(total_height * comb.num_primes);

    // --groupedSyrk (row_perm): only the nonzero entries, whose residues are
    // the only ones the grouped BLAS jobs read, in a compact buffer; the
    // window's places of the zero entries are left as they are
    if(row_perm != nullptr)
      {
        std::vector<const El::BigFloat *> x;
        std::vector<int> rows;
        x.reserve(total_height);
        rows.reserve(total_height);
        int offset = 0;
        std::for_each(consecutive_blocks_begin, consecutive_blocks_end,
                      [&](const auto &block) {
                        ASSERT(block.IsLocalCol(global_col));
                        ASSERT_EQUAL(block.LocalHeight(), block.Height());
                        const int jLoc = block.LocalCol(global_col);
                        for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
                          {
                            const auto &v = block.GetLocalCRef(iLoc, jLoc);
                            if(mpf_sgn(v.gmp_float.get_mpf_t()) != 0)
                              {
                                x.push_back(&v);
                                rows.push_back(offset + iLoc);
                              }
                          }
                        offset += block.LocalHeight();
                      });
        ASSERT_EQUAL(offset, total_height);
        const int n = x.size();
        column_residues_buffer_temp.resize(std::max<size_t>(
          column_residues_buffer_temp.size(), size_t(n) * comb.num_primes));
        if(batch != nullptr)
          {
            std::vector<const __mpf_struct *> xm(n);
            for(int c = 0; c < n; ++c)
              xm[c] = x[c]->gmp_float.get_mpf_t();
            if(n > 0)
              batch->residues(xm.data(), n, batch_residue_bits(),
                              column_residues_buffer_temp.data(), 1, n);
          }
        else
          {
            Fmpz_BigInt bigint_value;
            for(int c = 0; c < n; ++c)
              {
                bigint_value.from_BigFloat(*x[c]);
                bigint_to_residues(bigint_value, comb,
                                   column_residues_buffer_temp.data() + c, n);
              }
          }
        // runs of consecutive source rows with consecutive places
        const int j = global_col;
        for(int c0 = 0; c0 < n;)
          {
            const El::Int d0 = row_perm[residue_row_begin + rows[c0]];
            int c1 = c0 + 1;
            while(c1 < n && rows[c1] == rows[c0] + (c1 - c0)
                  && row_perm[residue_row_begin + rows[c1]] == d0 + (c1 - c0))
              ++c1;
            for(size_t prime_index = 0; prime_index < comb.num_primes;
                ++prime_index)
              copy_residues(
                block_residues_window.residues.at(prime_index).Buffer(d0, j),
                column_residues_buffer_temp.data() + prime_index * n + c0,
                c1 - c0);
            c0 = c1;
          }
        return;
      }
    // Compute locally residues for a given column global_col and all blocks
    if(batch != nullptr)
      {
        std::vector<const __mpf_struct *> x;
        x.reserve(total_height);
        std::for_each(consecutive_blocks_begin, consecutive_blocks_end,
                      [&](const auto &block) {
                        ASSERT(block.IsLocalCol(global_col));
                        ASSERT_EQUAL(block.LocalHeight(), block.Height());
                        const int jLoc = block.LocalCol(global_col);
                        for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
                          x.push_back(block.GetLocalCRef(iLoc, jLoc)
                                        .gmp_float.get_mpf_t());
                      });
        ASSERT_EQUAL(x.size(), size_t(total_height));
        batch->residues(x.data(), total_height, batch_residue_bits(),
                        column_residues_buffer_temp.data(), 1, prime_stride);
      }
    else
    {
      Fmpz_BigInt bigint_value;
      int data_offset = 0;
      std::for_each(
        consecutive_blocks_begin, consecutive_blocks_end,
        [&](const auto &block) {
          // For a given column jLoc, calculate all residues locally and put to column_residues
          ASSERT(block.IsLocalCol(global_col));
          ASSERT_EQUAL(block.LocalHeight(), block.Height());
          int jLoc = block.LocalCol(global_col);
          for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
            {
              bigint_value.from_BigFloat(block.GetLocalCRef(iLoc, jLoc));
              // pointer to the first residue
              double *data
                = column_residues_buffer_temp.data() + data_offset + iLoc;
              bigint_to_residues(bigint_value, comb, data, prime_stride);
            }
          data_offset += block.LocalHeight();
        });
      ASSERT_EQUAL(data_offset, total_height);
    }

    {
      // For each prime, copy column residues to shared memory window
      for(size_t prime_index = 0; prime_index < comb.num_primes; ++prime_index)
        {
          int j = global_col;

          auto &residue_matrix
            = block_residues_window.block_residues.at(prime_index)
                .at(group_index);

          double *src
            = column_residues_buffer_temp.data() + prime_index * prime_stride;
          Input_Residue *dest = residue_matrix.Buffer(residue_row_begin, j);
          copy_residues(dest, src, total_height);
        }
    }
  }

  using Star_Vr_Block = El::DistMatrix<El::BigFloat, El::STAR, El::VR>;

  void compute_column_residues(
    const size_t group_index,
    const std::vector<El::DistMatrix<El::BigFloat>> &bigint_input_matrix_blocks,
    const El::Int global_col, Fmpz_Comb &comb,
    Vertical_Block_Matrix_Residues_Window<Input_Residue>
      &input_block_residues_window,
    std::vector<double> &column_residues_buffer_temp, Batch_Crt *batch,
    const std::vector<std::optional<Star_Vr_Block>> &star_vr_blocks,
    const std::vector<const Trsm_Pool::Slot *> &pooled,
    const El::Int *row_perm)
  {
    // offset for current block in the residues window
    int residue_row_begin = 0;
    // For each column, merge consecutive blocks (e.g. index=3,4,5,6) that own this column locally,
    // compute residues for this column and memcpy the residues array to block_residues_window.
    const size_t num_blocks_local = bigint_input_matrix_blocks.size();
    for(size_t block_index_local = 0; block_index_local < num_blocks_local;
        ++block_index_local)
      {
        const auto curr_block
          = bigint_input_matrix_blocks.begin() + block_index_local;

        // The residues of this block are computed from the node's pool, by
        // any rank of the node
        if(!pooled.empty() && pooled[block_index_local] != nullptr)
          {
            residue_row_begin += curr_block->Height();
            continue;
          }

        // --residuesStarVR: a block on a grid with several rows was
        // copied to [STAR,VR]; the rank owning global_col there writes the
        // whole column at once
        if(!star_vr_blocks.empty() && star_vr_blocks[block_index_local])
          {
            const auto &copy = *star_vr_blocks[block_index_local];
            if(copy.IsLocalCol(global_col))
              compute_column_residues_for_consecutive_blocks(
                group_index, &copy, &copy + 1, residue_row_begin, global_col,
                comb, input_block_residues_window, column_residues_buffer_temp,
                batch, row_perm);
            residue_row_begin += curr_block->Height();
            continue;
          }

        if(!curr_block->IsLocalCol(global_col))
          {
            residue_row_begin += curr_block->Height();
            continue;
          }

        if(curr_block->Height() != curr_block->LocalHeight())
          {
            // If the rank owns only part of the column,
            // then residues of local elements are not stored consecutively in input_block_residues_window.
            // In that case, we cannot compute residues for the whole column locally
            // and then memcpy them to the shared window.
            // Thus we have to write residues one by one.
            //
            // This will happen if a block is distributed among 4+ ranks.
            // TODO: store blocks in DistMatrix<BigFloat, STAR, VR>
            // instead of default DistMatrix<BigFloat> === DistMatrix<BigFloat, MC, MR>,
            // so that each column will belong to a single rank.
            // See Elemental: A New Framework for Distributed Memory Dense Matrix Computations, Poulsen et al. (2016)
            // https://www.cs.utexas.edu/~flame/pubs/Elemental1.pdf (page 12)
            compute_column_residues_elementwise(
              *curr_block, group_index, residue_row_begin, global_col, comb,
              input_block_residues_window, batch, row_perm);

            residue_row_begin += curr_block->Height();
            continue;
          }

        // Take all blocks that:
        // - have consecutive indices
        // - own all elements of the current column global_col
        // Then, for each prime, all residues from these blocks
        // are stored consecutively in input_block_residues_window.
        int total_consecutive_height = curr_block->Height();
        size_t num_consecutive_blocks = 1;
        for(size_t delta = 1; block_index_local + delta < num_blocks_local;
            ++delta)
          {
            const auto next_block = curr_block + delta;
            if(!pooled.empty() && pooled[block_index_local + delta] != nullptr)
              break;
            if(!next_block->IsLocalCol(global_col))
              break;
            if(next_block->LocalHeight() != next_block->Height())
              break;

            ++num_consecutive_blocks;
            total_consecutive_height += next_block->Height();
          }

        compute_column_residues_for_consecutive_blocks(
          group_index, curr_block, curr_block + num_consecutive_blocks,
          residue_row_begin, global_col, comb, input_block_residues_window,
          column_residues_buffer_temp, batch, row_perm);

        residue_row_begin += total_consecutive_height;

        // Skip blocks processed in the previous line.
        block_index_local += num_consecutive_blocks - 1;
        // block_index_local now points to the last processed block,
        // i.e. at the start of the next iteration it will point to the first unprocessed block.
      }
  }
}

// Each rank computes residues for locally stored block elements and puts them into shared memory window.
// Memory access to the window is more expensive (up to ~10x in our tests) than access to local memory.
// Because of that, we want to compute many residues locally and then memcpy the resulting array to the window.
// For each prime, residues from all blocks on a node are stored in a Matrix<double> in a column-major order.
// It means that, for each column, elements from all blocks are stored consecutively.
//
// If a rank owns, e.g., the whole column 3 for blocks with indices (2,3,4,5),
// Then we can calculate residues for this column from all blocks combined, write them to a local array
// and then memcpy this array to the shared memory window.
// See compute_column_residues_for_consecutive_blocks().
//
// If residues don't form a contiguous memory range (e.g. rank owns only half of the column elements),
// then we calculate residues for each element separately and put them into shared memory window one by one.
// See compute_column_residues_elementwise().
//
// We calculate first skip_rows rows,
// and then fill the input window with as many remaining rows as we can
// (if the window height is small, we have to call compute_block_residues() several times)
template <class TBlocks>
void BigInt_Shared_Memory_Syrk_Context::compute_block_residues_any(
  Vertical_Block_Matrix_Residues_Window<Input_Residue> &grouped_block_residues_window,
  const TBlocks &bigint_input_matrix_blocks, El::Int skip_rows,
  El::Range<El::Int> col_range, Timers &timers,
  El::Matrix<int32_t> &block_timings_ms, const size_t pass)
{
  Scoped_Timer compute_residues_timer(timers, "compute_residues");
  {
    Scoped_Timer compute_and_write_timer(timers, "compute_and_write");
    // How many block rows we want to write to the window
    int target_height = input_group_height_per_prime();
    int width = col_range.end - col_range.beg;
    ASSERT(col_range.beg >= 0 && width > 0, DEBUG_STRING(col_range.beg),
           DEBUG_STRING(col_range.end));

    // --batchResidues: residues by BLAS (see above)
    Batch_Crt *batch = nullptr;
    {
      if(options.batch_residues && Batch_Crt::supported(comb))
        {
          if(!batch_crt)
            batch_crt = std::make_unique<Batch_Crt>(comb);
          batch = batch_crt.get();
        }
    }
    // --residuesStarVR: a block on a grid
    // with several process rows has no rank holding whole columns, so its
    // residues were written entry by entry, num_primes scattered writes per
    // entry (the dominant cost of compute_and_write on large SDPs). Copy such
    // blocks to [STAR,VR] first (each column on one rank; SDPB's Readme TODO):
    // the same values go to the same places of the window, column by column.
    // The decision uses the grid shape, so it is the same on all ranks of the
    // group (the copy is collective over the block's grid).
    // With the node-shared block solve and batched residues: the residues of
    // the blocks in the node's Trsm_Pool
    // (blocks on multi-rank grids) are computed from the pool's shared
    // window by any rank of the node, instead of a [STAR,VR] copy and a
    // conversion by the block's own ranks while the others wait at the
    // fence. The grid writes the normalized rows of this call into the
    // pool's B records and opens the task; after its own blocks' residues
    // every rank converts chunks of columns of the open tasks. The values
    // written to the residue window are the same.
    Trsm_Pool *pool = Trsm_Pool::current();
    if(batch == nullptr)
      pool = nullptr;
    // With a split input window (input_window_split_factor > 1) each group
    // skips its own number of rows per pass (pass x that group's window
    // height): help_residues() is given the pass, not this rank's skip_rows
    // (with skip_rows, other groups' tasks read the wrong rows: n14X default
    // 832 on 2 nodes, split factor 2, failed Q's range check).
    std::vector<const Trsm_Pool::Slot *> pooled;
    // grouped product: each row's place in the window (rows of this MPI
    // group, numbered from its start); the window holds all rows then
    const El::Int *row_perm = nullptr;
    if(grouped_row_perm != nullptr)
      row_perm = grouped_row_perm->data() + group_row_offsets.at(group_index);
    std::vector<double> column_residues_buffer_temp;
    // Pool slots are shared across ranks. All other flat blocks can feed
    // the residue converter directly from their local limbs.
    constexpr bool flat = std::is_same_v<TBlocks, std::vector<Flat_Block>>;
    if constexpr(flat)
      {
        struct View_Spec
        {
          size_t local_block;
          int row_begin, row_end;
        };
        std::vector<View_Spec> specs;
        for(size_t local_block = 0;
            local_block < bigint_input_matrix_blocks.size(); ++local_block)
          {
            const auto &block = bigint_input_matrix_blocks[local_block];
            if(target_height == 0)
              break;
            ASSERT(target_height > 0, DEBUG_STRING(target_height));
            const auto height = block.Height();
            ASSERT(skip_rows >= 0, DEBUG_STRING(skip_rows));
            if(skip_rows >= height)
              {
                skip_rows -= height;
                continue;
              }
            const int row_begin = skip_rows;
            const int row_end = std::min<int>(height, row_begin + target_height);
            specs.push_back({local_block, row_begin, row_end});
            skip_rows = 0;
            target_height -= row_end - row_begin;
          }
        // the remaining rows are zeros (as the dist path's zero block)
        const int zero_height = target_height;
        target_height = 0;
        const size_t num_views = specs.size() + (zero_height > 0 ? 1 : 0);
        {
          int views_height = zero_height;
          for(const auto &spec : specs)
            views_height += spec.row_end - spec.row_begin;
          ASSERT_EQUAL(views_height, input_group_height_per_prime());
        }
        if(pool != nullptr)
          {
            Scoped_Timer to_pool_timer(timers, "to_pool");
            pool->begin_residue_call();
            pooled.assign(num_views, nullptr);
            for(size_t b = 0; b < specs.size(); ++b)
              {
                const Trsm_Pool::Slot *slot = pool->find(
                  block_index_local_to_global.at(specs[b].local_block));
                if(slot == nullptr)
                  continue;
                pooled[b] = slot;
                const auto &block
                  = bigint_input_matrix_blocks[specs[b].local_block];
                const El::mpi::Comm &comm = block.Grid().Comm();
                if(El::mpi::Rank(comm) == 0)
                  pool->reset_residues(*slot);
                Shared_BigFloat_Array B(Shared_BigFloat_Array::Attach(),
                                        pool->B_memory(*slot));
                const size_t P = slot->spec.n;
                for(El::Int jLoc = 0; jLoc < block.LocalWidth(); ++jLoc)
                  {
                    const El::Int j = block.GlobalCol(jLoc);
                    if(j < col_range.beg || j >= col_range.end)
                      continue;
                    for(El::Int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
                      {
                        const El::Int i = block.GlobalRow(iLoc);
                        if(i < specs[b].row_begin || i >= specs[b].row_end)
                          continue;
                        const size_t index = size_t(i) + size_t(j) * P;
                        __mpf_struct v = B.view(index);
                        const __mpf_struct x = block.view(iLoc, jLoc);
                        // W of a pooled block is these records
                        if(x._mp_d == v._mp_d)
                          continue;
                        mpf_set(&v, &x);
                        B.publish(index, v);
                      }
                  }
                pool->barrier(comm);
                if(El::mpi::Rank(comm) == 0)
                  pool->open_residues(*slot);
              }
          }
        Scoped_Timer flat_timer(timers, "flat_residues");
        std::vector<__mpf_struct> values;
        std::vector<mpf_srcptr> inputs;
        std::vector<El::Int> destination_rows;
        Fmpz_BigInt bigint_value;
        const auto &first_grid = bigint_input_matrix_blocks.at(0).Grid();
        for(El::Int j = 0; j < width; ++j)
          {
            values.clear();
            destination_rows.clear();
            El::Int row_offset = 0;
            for(size_t b = 0; b < specs.size(); ++b)
              {
                const auto &spec = specs[b];
                const auto &block
                  = bigint_input_matrix_blocks[spec.local_block];
                const El::Int col = col_range.beg + j;
                if((pooled.empty() || !pooled[b]) && block.IsLocalCol(col))
                  {
                    const El::Int jLoc = block.LocalCol(col);
                    const El::Int begin = El::Length(
                      spec.row_begin, block.ColShift(), block.ColStride());
                    const El::Int end = El::Length(
                      spec.row_end, block.ColShift(), block.ColStride());
                    if(!row_perm || block.kept_column(jLoc))
                      for(El::Int i = begin; i < end; ++i)
                        {
                          auto x = block.view(i, jLoc);
                          if(row_perm && !x._mp_size)
                            continue;
                          const El::Int row
                            = row_offset + block.GlobalRow(i) - spec.row_begin;
                          values.push_back(x);
                          destination_rows.push_back(row_perm ? row_perm[row]
                                                              : row);
                        }
                  }
                row_offset += spec.row_end - spec.row_begin;
              }
            const size_t n = values.size();
            column_residues_buffer_temp.resize(n * comb.num_primes);
            if(batch)
              {
                inputs.resize(n);
                for(size_t i = 0; i < n; ++i)
                  inputs[i] = &values[i];
                batch->residues(inputs.data(), n, batch_residue_bits(),
                                column_residues_buffer_temp.data(), 1, n);
              }
            else
              for(size_t i = 0; i < n; ++i)
                {
                  fmpz_set_mpf(bigint_value.value, &values[i]);
                  bigint_to_residues(bigint_value, comb,
                                     column_residues_buffer_temp.data() + i,
                                     n);
                }

            // Each [MC,MR] owner writes its own rows in the node window.
            // Combine adjacent writes for whole columns on single-row grids.
            for(size_t first = 0; first < n;)
              {
                size_t end = first + 1;
                while(end < n
                      && destination_rows[end]
                           == destination_rows[end - 1] + 1)
                  ++end;
                for(size_t k = 0; k < comb.num_primes; ++k)
                  {
                    auto &matrix
                      = row_perm
                          ? grouped_block_residues_window.residues.at(k)
                          : grouped_block_residues_window.block_residues.at(k)
                              .at(group_index);
                    copy_residues(matrix.Buffer(destination_rows[first], j),
                                   column_residues_buffer_temp.data() + k * n
                                     + first,
                                   end - first);
                  }
                first = end;
              }
            if(!row_perm && zero_height && first_grid.Rank() == 0)
              for(auto &groups : grouped_block_residues_window.block_residues)
                std::fill_n(groups.at(group_index).Buffer(row_offset, j),
                            zero_height, Input_Residue(0));
          }
      }
    else
      {
      // block_views contains subset of block rows that will be processed
      // in the current step.
      std::vector<El::DistMatrix<El::BigFloat>> block_views;
      // Each view's block (local index) and its first row there
      ASSERT_EQUAL(skip_rows, El::Int(pass) * target_height);
      std::vector<size_t> view_block;
      std::vector<int> view_row_begin;
      for(size_t local_block = 0;
          local_block < bigint_input_matrix_blocks.size(); ++local_block)
        {
          const auto &block = bigint_input_matrix_blocks[local_block];
          if(target_height == 0)
            break;
          ASSERT(target_height > 0, DEBUG_STRING(target_height));
          const auto height = block.Height();
          ASSERT(skip_rows >= 0, DEBUG_STRING(skip_rows));
          if(skip_rows >= height)
            {
              skip_rows -= height;
              continue;
            }
          const int row_begin = skip_rows;
          const int row_end = std::min(height, row_begin + target_height);

          auto &block_view = block_views.emplace_back();
          El::LockedView(block_view, block, El::Range<int>(row_begin, row_end),
                         col_range);
          ASSERT(block_view.Viewing());
          view_block.push_back(local_block);
          view_row_begin.push_back(row_begin);

          skip_rows = 0;
          target_height -= row_end - row_begin;
        }
      if(target_height > 0)
        {
          // Fill remaining rows with zeros.
          // TODO: write zeros directly to residue window?
          // That would be faster, but it's hardly a bottleneck.
          // So we go with a simple solution for now.
          const auto &grid = bigint_input_matrix_blocks.at(0).Grid();
          auto &zero_block
            = block_views.emplace_back(target_height, width, grid);
          El::Zero(zero_block);
          target_height = 0;
        }

      {
        // Sanity check
        const int block_views_height = std::transform_reduce(
          block_views.begin(), block_views.end(), 0, std::plus{},
          [](const auto &matrix) { return matrix.Height(); });
        ASSERT_EQUAL(block_views_height, input_group_height_per_prime());
      }

      if(pool != nullptr)
        {
          Scoped_Timer to_pool_timer(timers, "to_pool");
          pool->begin_residue_call();
          pooled.assign(block_views.size(), nullptr);
          for(size_t b = 0; b < view_block.size(); ++b)
            {
              const Trsm_Pool::Slot *slot
                = pool->find(block_index_local_to_global.at(view_block[b]));
              if(slot == nullptr)
                continue;
              pooled[b] = slot;
              const auto &view = block_views[b];
              const El::mpi::Comm &comm = view.Grid().Comm();
              if(El::mpi::Rank(comm) == 0)
                pool->reset_residues(*slot);
              Shared_BigFloat_Array B(Shared_BigFloat_Array::Attach(),
                                      pool->B_memory(*slot));
              const size_t P = slot->spec.n;
              for(int jLoc = 0; jLoc < view.LocalWidth(); ++jLoc)
                for(int iLoc = 0; iLoc < view.LocalHeight(); ++iLoc)
                  {
                    const size_t index
                      = size_t(view_row_begin[b] + view.GlobalRow(iLoc))
                        + size_t(col_range.beg + view.GlobalCol(jLoc)) * P;
                    __mpf_struct v = B.view(index);
                    mpf_set(&v,
                            view.GetLocalCRef(iLoc, jLoc).gmp_float.get_mpf_t());
                    B.publish(index, v);
                  }
              pool->barrier(comm);
              if(El::mpi::Rank(comm) == 0)
                pool->open_residues(*slot);
            }
        }
      std::vector<std::optional<Star_Vr_Block>> star_vr_blocks;
      {
        if(residues_star_vr)
          {
            Scoped_Timer star_vr_timer(timers, "star_vr");
            star_vr_blocks.resize(block_views.size());
            for(size_t b = 0; b < block_views.size(); ++b)
              if(block_views[b].Grid().Height() > 1
                 && (pooled.empty() || pooled[b] == nullptr))
                star_vr_blocks[b].emplace(block_views[b]);
          }
      }
      for(int global_col = 0; global_col < width; ++global_col)
        {
          compute_column_residues(group_index, block_views, global_col, comb,
                                  grouped_block_residues_window,
                                  column_residues_buffer_temp, batch,
                                  star_vr_blocks, pooled, row_perm);
        }
      }
    if(pool != nullptr)
      {
        Scoped_Timer pool_timer(timers, "pool_residues");
        const size_t num_primes = comb.num_primes;
        const long bits = batch_residue_bits();
        std::vector<__mpf_struct> structs;
        std::vector<const __mpf_struct *> x;
        std::vector<double> buffer;
        // grouped product: the group holding a place of the window (nullptr:
        // an all-zero row, never read), and whether a column is in its runs
        std::vector<const Row_Group *> groups_by_row;
        if(row_groups != nullptr)
          {
            for(const auto &g : *row_groups)
              groups_by_row.push_back(&g);
            std::sort(groups_by_row.begin(), groups_by_row.end(),
                      [](const Row_Group *a, const Row_Group *b) {
                        return a->row_begin < b->row_begin;
                      });
          }
        const auto group_of_place = [&](const El::Int d) -> const Row_Group * {
          auto it
            = std::upper_bound(groups_by_row.begin(), groups_by_row.end(), d,
                               [](const El::Int v, const Row_Group *g) {
                                 return v < g->row_begin;
                               });
          if(it == groups_by_row.begin())
            return nullptr;
          const Row_Group *g = *std::prev(it);
          return d < g->row_end ? g : nullptr;
        };
        const auto column_in_runs = [](const Row_Group &g, const El::Int c) {
          auto it = std::upper_bound(
            g.col_runs.begin(), g.col_runs.end(), c,
            [](const El::Int v, const El::Range<El::Int> &r) {
              return v < r.beg;
            });
          return it != g.col_runs.begin() && c < std::prev(it)->end;
        };
        pool->help_residues(
          pass, width,
          [&](const size_t group) {
            return long(grouped_block_residues_window.block_residues.at(0)
                          .at(group)
                          .Height());
          },
          [&](const Trsm_Pool::Slot &slot,
              const Trsm_Pool::Residue_Task &task, const int c0,
              const int c1) {
            // as compute_column_residues_for_consecutive_blocks, for one
            // block read from the pool
            Shared_BigFloat_Array B(Shared_BigFloat_Array::Attach(),
                                    pool->B_memory(slot));
            const size_t P = slot.spec.n;
            const int h = task.height;
            // grouped product: the places of the rows of the slot's MPI group
            const El::Int *slot_perm
              = grouped_row_perm == nullptr
                  ? nullptr
                  : grouped_row_perm->data()
                      + group_row_offsets.at(slot.spec.group_index);
            structs.resize(h);
            x.resize(h);
            buffer.resize(size_t(h) * num_primes);
            for(int j = c0; j < c1; ++j)
              {
                const size_t column = size_t(col_range.beg + j) * P;
                for(int e = 0; e < h; ++e)
                  {
                    structs[e] = B.view(size_t(task.row_begin + e) + column);
                    x[e] = &structs[e];
                  }
                batch->residues(x.data(), h, bits, buffer.data(), 1, h);
                if(slot_perm == nullptr)
                  {
                    for(size_t prime = 0; prime < num_primes; ++prime)
                      copy_residues(
                        grouped_block_residues_window.block_residues.at(prime)
                          .at(slot.spec.group_index)
                          .Buffer(task.residue_row_begin, j),
                        buffer.data() + prime * size_t(h), h);
                    continue;
                  }
                // grouped product: each row to its place in the window, in
                // runs of consecutive places of one group. Only where the
                // grouped BLAS jobs read: the column must be in the row's
                // group's runs (a place outside them holds an
                // exact zero that is never read; writing it would touch,
                // and in a fresh process allocate, its page)
                const El::Int global_col = col_range.beg + j;
                for(int e0 = 0; e0 < h;)
                  {
                    const El::Int d0 = slot_perm[task.residue_row_begin + e0];
                    const Row_Group *g0 = group_of_place(d0);
                    int e1 = e0 + 1;
                    while(e1 < h
                          && slot_perm[task.residue_row_begin + e1]
                               == d0 + (e1 - e0)
                          && group_of_place(d0 + (e1 - e0)) == g0)
                      ++e1;
                    if(g0 == nullptr || !column_in_runs(*g0, global_col))
                      {
                        e0 = e1;
                        continue;
                      }
                    for(size_t prime = 0; prime < num_primes; ++prime)
                      copy_residues(
                        grouped_block_residues_window.residues.at(prime)
                          .Buffer(d0, j),
                        buffer.data() + prime * size_t(h) + e0, e1 - e0);
                    e0 = e1;
                  }
              }
          });
      }

    // Update block timings.
    // Take total time and split it among local blocks, proportionally to block height

    Scoped_Timer block_timing_timer(timers, "block_timing");
    const auto total_time_ms = compute_and_write_timer.elapsed_milliseconds();

    ASSERT_EQUAL(bigint_input_matrix_blocks.size(),
                 block_index_local_to_global.size());
    constexpr auto get_size
      = [](auto &block) { return block.LocalHeight() * block.LocalWidth(); };
    const auto total_size = std::transform_reduce(
      bigint_input_matrix_blocks.cbegin(), bigint_input_matrix_blocks.cend(),
      0, std::plus{}, get_size);
    // Average time spent on one block element
    const double time_per_element = (double)total_time_ms / total_size;

    // total_size=0 e.g. if we have single 1x1 block distributed to 2 ranks.
    // Then rank=1 doesn't have any elements
    if(total_size > 0)
      {
        for(size_t local_block_index = 0;
            local_block_index < block_index_local_to_global.size();
            ++local_block_index)
          {
            auto block_size
              = get_size(bigint_input_matrix_blocks.at(local_block_index));
            double time = block_size * time_per_element;
            auto global_block_index
              = block_index_local_to_global.at(local_block_index);
            block_timings_ms(global_block_index, 0) += std::round(time);
          }
      }
  }

  // wait for all ranks to fill input_block_residues_window
  Scoped_Timer fence_timer(timers, "fence");
  grouped_block_residues_window.Fence();
}
void BigInt_Shared_Memory_Syrk_Context::compute_block_residues(
  Vertical_Block_Matrix_Residues_Window<Input_Residue> &grouped_block_residues_window,
  const std::vector<El::DistMatrix<El::BigFloat>> &bigint_input_matrix_blocks,
  El::Int skip_rows, El::Range<El::Int> col_range, Timers &timers,
  El::Matrix<int32_t> &block_timings_ms, const size_t pass)
{
  compute_block_residues_any(grouped_block_residues_window,
                             bigint_input_matrix_blocks, skip_rows, col_range,
                             timers, block_timings_ms, pass);
}

void BigInt_Shared_Memory_Syrk_Context::compute_block_residues(
  Vertical_Block_Matrix_Residues_Window<Input_Residue> &grouped_block_residues_window,
  const std::vector<Flat_Block> &bigint_input_matrix_blocks,
  El::Int skip_rows, El::Range<El::Int> col_range, Timers &timers,
  El::Matrix<int32_t> &block_timings_ms, const size_t pass)
{
  compute_block_residues_any(grouped_block_residues_window,
                             bigint_input_matrix_blocks, skip_rows, col_range,
                             timers, block_timings_ms, pass);
}

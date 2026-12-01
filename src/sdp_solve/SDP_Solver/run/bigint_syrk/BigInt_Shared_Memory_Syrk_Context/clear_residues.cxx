#include "../BigInt_Shared_Memory_Syrk_Context.hxx"

// Set the input and output residues the BLAS jobs use to zero
void BigInt_Shared_Memory_Syrk_Context::clear_residues(
  const Job_Schedule &blas_job_schedule, const El::Int offset_I,
  const El::Int offset_J)
{
  // "First touch": each rank is accessing (and setting to zero) the parts of shared memory window
  // that it will use for BLAS jobs.
  // This should improve BLAS performance due to better memory pinning across the cores
  // and thus faster memory access.
  // See e.g.:
  // A Performance Evaluation of MPI Shared Memory Programming, DAVID KARLBOM Master's Thesis (2016)
  // https://www.diva-portal.org/smash/get/diva2:938293/FULLTEXT01.pdf
  // NB:
  // 1) This is not optimal for calculating residues.
  // 2) Memory is allocated in pages (=4096B), and submatrix size is not equal to page size.
  //    This means that pinning is far from perfect.
  //
  // With the grouped product (pass_row_groups not empty), only
  // what the job's BLAS calls read is touched in the input windows: for each
  // pass, each group's rows times its column runs within the job's columns
  // (do_grouped_blas_job reads nothing else). The rest of the input window
  // holds only exact zeros that are never read, nor written (their residues
  // are not computed), so its pages are never touched and never allocated.
  // In a fresh process this first touch is most of the first row: the pages
  // of /dev/shm are 4 KiB (no huge pages for shared memory on Expanse), and
  // they fault in at ~1.7-1.9 GB/s a node (on a large problem, 23.5 s of a 43 s row 1).
  // Q's tiles are cleared whole, as before.
  const bool grouped = !pass_row_groups.empty();
  std::vector<El::Range<El::Int>> runs;
  // zero matrix(rows of each group, its column runs within [cols) of the
  // window); offset: the first global column of P in the window
  const auto zero_read_set
    = [&](El::Matrix<Input_Residue> &matrix, const El::Range<El::Int> &cols,
          const El::Int offset) {
        El::Matrix<Input_Residue> submatrix;
        for(const auto &groups : pass_row_groups)
          for(const auto &g : groups)
            {
              runs.clear();
              for(const auto &r : g.col_runs)
                {
                  const auto b = std::max(r.beg, offset + cols.beg);
                  const auto e = std::min(r.end, offset + cols.end);
                  if(b < e)
                    runs.emplace_back(b - offset, e - offset);
                }
              for(const auto &r : runs)
                {
                  El::View(submatrix, matrix,
                           El::Range<El::Int>(g.row_begin, g.row_end), r);
                  El::Zero(submatrix);
                }
            }
      };
  const auto rank = shared_memory_comm.Rank();
  for(const auto &job : blas_job_schedule.jobs_by_rank.at(rank))
    {
      auto &input_window_A = *input_grouped_block_residues_window_A;
      auto &input_window_B = input_grouped_block_residues_window_B == nullptr
                               ? *input_grouped_block_residues_window_A
                               : *input_grouped_block_residues_window_B;
      auto &input_matrix_A = input_window_A.residues.at(job.prime_index);
      auto &input_matrix_B = input_window_B.residues.at(job.prime_index);
      auto &output_matrix
        = output_residues_window->residues.at(job.prime_index);

      const El::Range<El::Int> all_rows(0, input_matrix_A.Height());
      El::Matrix<Input_Residue> submatrix;

      if(grouped)
        {
          zero_read_set(input_matrix_A, job.I, offset_I);
          if(job.I.beg != job.J.beg
             || input_matrix_A.Buffer() != input_matrix_B.Buffer())
            zero_read_set(input_matrix_B, job.J, offset_J);
        }
      else
        {
          // P_I = 0
          El::View(submatrix, input_matrix_A, all_rows, job.I);
          ASSERT_EQUAL(submatrix.LockedBuffer(),
                       input_matrix_A.LockedBuffer(0, job.I.beg));
          El::Zero(submatrix);

          // P_J = 0
          if(job.I.beg != job.J.beg
             || input_matrix_A.Buffer() != input_matrix_B.Buffer())
            {
              El::View(submatrix, input_matrix_B, all_rows, job.J);
              ASSERT_EQUAL(submatrix.LockedBuffer(),
                           input_matrix_B.LockedBuffer(0, job.J.beg));
              El::Zero(submatrix);
            }
        }

      // Q_IJ = 0
      El::Matrix<double> output_submatrix;
      El::View(output_submatrix, output_matrix, job.I, job.J);
      ASSERT_EQUAL(output_submatrix.LockedBuffer(),
                   output_matrix.LockedBuffer(job.I.beg, job.J.beg));
      El::Zero(output_submatrix);
    }

  output_residues_window->Fence();
  input_grouped_block_residues_window_A->Fence();
  if(input_grouped_block_residues_window_B != nullptr)
    input_grouped_block_residues_window_B->Fence();
}
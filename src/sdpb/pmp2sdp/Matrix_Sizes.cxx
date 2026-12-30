#include "Matrix_Sizes.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

void print_matrix_sizes(
  const int &rank, const std::vector<El::BigFloat> &dual_objective_b,
  const std::vector<Dual_Constraint_Group> &dual_constraint_groups)
{
  if(rank == 0)
    {
      El::Output("---------------------");
      El::Output("Matrix sizes and RAM estimates:");
      El::Output("---------------------");
    }

  size_t N = dual_objective_b.size();
  size_t my_P = 0; // P' for a given group

  // Hereafter XXX_elements means number of nonzero elements in XXX
  size_t my_constraint_matrix_elements = 0;
  size_t my_bilinear_bases_elements = 0;
  size_t my_bilinear_pairing_block_elements = 0;
  size_t my_psd_elements = 0;
  size_t my_schur_elements = 0;
  for(auto &group : dual_constraint_groups)
    {
      my_P += group.constraint_constants.size();

      my_constraint_matrix_elements += group.constraint_matrix.MemorySize();
      my_bilinear_bases_elements += group.bilinear_bases[0].MemorySize()
                                    + group.bilinear_bases[1].MemorySize();

      // variables stored in Block_Info
      size_t dimensions = group.dim;
      size_t num_points = group.num_points; // see write_blocks()

      // See Block_Info::schur_block_sizes()
      size_t schur_width = num_points * dimensions * (dimensions + 1) / 2;
      my_schur_elements += schur_width * schur_width;

      // See Block_Info::bilinear_pairing_block_sizes()
      // two blocks, each one has same size
      size_t bilinear_pairing_block_width = num_points * dimensions;
      my_bilinear_pairing_block_elements
        += 2 * bilinear_pairing_block_width * bilinear_pairing_block_width;

      // See Block_Info::psd_matrix_block_sizes()
      // for each group we have two psd square matrix blocks, with width
      // psd_even and psd_odd
      auto psd_even = dimensions * ((num_points + 1) / 2);
      auto psd_odd = dimensions * num_points - psd_even;
      my_psd_elements += psd_even * psd_even + psd_odd * psd_odd;
    }
  SDPB_ASSERT(my_P * N == my_constraint_matrix_elements,
         "sum(P'*N) != #(B bands): P'=", my_P, ", N=", N,
         "#(B bands)=", my_constraint_matrix_elements);

  // NB: Reduce should be called on all ranks, its result used only on rank 0!
  auto reduce_sum = [](size_t item) {
    return El::mpi::Reduce(item, El::mpi::SUM, 0, El::mpi::COMM_WORLD);
  };

  size_t B_matrix_elements = reduce_sum(my_constraint_matrix_elements);
  size_t bilinear_pairing_block_elements
    = reduce_sum(my_bilinear_pairing_block_elements);
  size_t psd_blocks_elements = reduce_sum(my_psd_elements);
  size_t schur_elements = reduce_sum(my_schur_elements);
  size_t P = reduce_sum(my_P);
  size_t bilinear_bases_elements = reduce_sum(my_bilinear_bases_elements);

  if(rank == 0)
    {
      // BigFloat stores some data members + pointer to limbs.
      // See also https://gmplib.org/manual/Float-Internals
      const size_t big_float_bytes
        = sizeof(El::BigFloat) + El::gmp::num_limbs * sizeof(mp_limb_t);

      size_t Q_matrix_size = N * N;
      size_t total_size
        = 2 * B_matrix_elements + 9 * psd_blocks_elements + 2 * schur_elements
          + 2 * bilinear_pairing_block_elements + Q_matrix_size;

      std::vector<std::pair<std::string, size_t>> sizes{
        {"P (primal objective)", P},
        {"N (dual objective)", N},
        {"B matrix (PxN) - free_var_matrix, schur_off_diagonal",
         B_matrix_elements},
        {"Q matrix (NxN)", Q_matrix_size},
        {"Bilinear bases", bilinear_bases_elements},
        {"Bilinear pairing blocks - A_x_inv, A_y",
         bilinear_pairing_block_elements},
        // R,Z - from compute_search_direction(), TODO we shall account for them only if peak usage is there.
        {"PSD blocks - X, Y, primal_residues, X_chol, Y_chol, dX, dY, XY, R, "
         "Z",
         psd_blocks_elements},
        {"Schur (PxP block diagonal) - schur_complement, "
         "schur_complement_cholesky",
         schur_elements},
        {"Total (without shared windows) = 2#(B) + 10#(PSD) + 2#(S) + "
         "2#(Bilinear pairing) + #(Q)",
         total_size},
      };

      El::Output("BigFloat, bytes: ", big_float_bytes);
      for(auto &[key, value] : sizes)
        {
          El::Output(key, ": ", value, " elements, ",
                     pretty_print_bytes(value * big_float_bytes, true));
        }
      El::Output(
        "NB: in addition to that, SDPB will allocate shared memory "
        "windows (for calculating Q), within --maxSharedMemory limit.");
      El::Output("---------------------");
    }
}
}

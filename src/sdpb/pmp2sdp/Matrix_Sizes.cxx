#include "sdpb/sdpb_util/BuildString.hxx"
#include "Matrix_Sizes.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <string>
#include <utility>
#include <vector>

namespace Sdpb
{
void Matrix_Sizes::add(const Dual_Constraint_Group &group)
{
  P += group.constraint_constants.size();
  constraint_matrix
    += group.constraint_matrix.Height() * group.constraint_matrix.Width();
  bilinear_bases
    += group.bilinear_bases[0].Height() * group.bilinear_bases[0].Width()
       + group.bilinear_bases[1].Height() * group.bilinear_bases[1].Width();

  // variables stored in Block_Info
  const size_t dimensions = group.dim;
  const size_t num_points = group.num_points;

  // See Block_Info::schur_block_sizes()
  const size_t schur_width = num_points * dimensions * (dimensions + 1) / 2;
  schur_blocks += schur_width * schur_width;

  // See Block_Info::bilinear_pairing_block_sizes()
  // two blocks, each one has same size
  const size_t bilinear_pairing_block_width = num_points * dimensions;
  bilinear_pairing_blocks
    += 2 * bilinear_pairing_block_width * bilinear_pairing_block_width;

  // See Block_Info::psd_matrix_block_sizes()
  // for each group we have two psd square matrix blocks, with width
  // psd_even and psd_odd
  const auto psd_even = dimensions * ((num_points + 1) / 2);
  const auto psd_odd = dimensions * num_points - psd_even;
  psd_blocks += psd_even * psd_even + psd_odd * psd_odd;
}

void Matrix_Sizes::check_width(const size_t N) const
{
  SDPB_ASSERT(P * N == constraint_matrix, "sum(P'*N) != #(B bands): P'=", P,
              ", N=", N, ", #(B bands)=", constraint_matrix);
}

void Matrix_Sizes::print(const size_t N) const
{
  // Hereafter XXX_elements means number of nonzero elements in XXX

  // NB: Reduce should be called on all ranks, its result used only on rank 0!
  auto reduce_sum = [](size_t item) {
    mpi::Reduce(&item, 1, mpi::SUM, 0);
    return item;
  };

  const size_t B_matrix_elements = reduce_sum(constraint_matrix);
  const size_t bilinear_pairing_block_elements
    = reduce_sum(bilinear_pairing_blocks);
  const size_t psd_blocks_elements = reduce_sum(psd_blocks);
  const size_t schur_elements = reduce_sum(schur_blocks);
  const size_t total_P = reduce_sum(P);
  const size_t bilinear_bases_elements = reduce_sum(bilinear_bases);

  if(mpi::Rank() != 0)
    return;
  Output("---------------------");
  Output("Matrix sizes and RAM estimates:");
  Output("---------------------");

  // BigFloat stores some data members + pointer to limbs.
  // See also https://gmplib.org/manual/Float-Internals
  const size_t big_float_bytes
    = sizeof(BigFloat) + BigFloat().NumLimbs() * sizeof(mp_limb_t);

  const size_t Q_matrix_size = N * N;
  const size_t total_size
    = 2 * B_matrix_elements + 9 * psd_blocks_elements + 2 * schur_elements
      + 2 * bilinear_pairing_block_elements + Q_matrix_size;

  const std::vector<std::pair<std::string, size_t>> sizes{
    {"P (primal objective)", total_P},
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
    {"Total = 2#(B) + 10#(PSD) + 2#(S) + "
     "2#(Bilinear pairing) + #(Q)",
     total_size},
  };

  Output("BigFloat, bytes: ", big_float_bytes);
  for(const auto &[key, value] : sizes)
    {
      Output(key, ": ", value, " elements, ",
             pretty_print_bytes(value * big_float_bytes, true));
    }
  Output("NB: SDPB needs more than that, e.g. for calculating Q. It prints "
         "its own estimate when it starts.");
  Output("---------------------");
}
}

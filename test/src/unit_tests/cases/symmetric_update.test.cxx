// SDPB's dY = -symmetrize(...), dY *= alpha, Y += dY must
// keep Y exactly symmetric, on one rank and when a block is distributed over
// several. With Elemental before EL_EXACT_UNIT_SCALING it didn't:
// symmetrize()'s block += transpose was El::Axpy(1, ...), whose 1 * t_ij
// dropped t_ij's guard limb, so (i,j) and (j,i) could differ in the last
// limb, and El::MakeSymmetric on a DistMatrix mirrored without the guard limb.
#include <catch2/catch_amalgamated.hpp>
#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb_util/Environment.hxx"
#include "unit_tests/util/util.hxx"

#include <gmp.h>
#include <random>

namespace
{
  // Same value on every rank (seeded): mantissa with all bits random, a
  // random sign and a binary exponent in [-emax, emax]
  El::BigFloat random_entry(std::mt19937_64 &rng, gmp_randstate_t state,
                            int emax)
  {
    // x / 3 fills every limb an mpf holds, the guard limb included, as
    // SDPB's products and solves do (mpf_urandomb alone leaves it empty)
    El::BigFloat x;
    mpf_urandomb(x.gmp_float.get_mpf_t(), state, El::gmp::Precision());
    x /= El::BigFloat(3);
    const int e = int(rng() % (2 * emax + 1)) - emax;
    if(e >= 0)
      mpf_mul_2exp(x.gmp_float.get_mpf_t(), x.gmp_float.get_mpf_t(), e);
    else
      mpf_div_2exp(x.gmp_float.get_mpf_t(), x.gmp_float.get_mpf_t(), -e);
    if(rng() % 2)
      x = -x;
    return x;
  }

  El::Matrix<El::BigFloat>
  random_global(int n, uint64_t seed, int emax, bool symmetric)
  {
    std::mt19937_64 rng(seed);
    gmp_randstate_t state;
    gmp_randinit_default(state);
    gmp_randseed_ui(state, seed);
    El::Matrix<El::BigFloat> A(n, n);
    for(int j = 0; j < n; ++j)
      for(int i = 0; i < n; ++i)
        {
          if(symmetric && i < j)
            A.Set(i, j, A.Get(j, i));
          else
            A.Set(i, j, random_entry(rng, state, emax));
        }
    gmp_randclear(state);
    return A;
  }

  void set_from_global(El::DistMatrix<El::BigFloat> &D,
                       const El::Matrix<El::BigFloat> &G)
  {
    for(int jLoc = 0; jLoc < D.LocalWidth(); ++jLoc)
      for(int iLoc = 0; iLoc < D.LocalHeight(); ++iLoc)
        D.SetLocal(iLoc, jLoc, G.Get(D.GlobalRow(iLoc), D.GlobalCol(jLoc)));
  }

  // Number of (i, j), i > j, whose entries differ in any bit (mpf_cmp),
  // over all ranks of the block's grid
  int count_asymmetric(const El::DistMatrix<El::BigFloat> &D)
  {
    El::DistMatrix<El::BigFloat, El::STAR, El::STAR> S(D);
    int count = 0;
    for(int j = 0; j < S.Height(); ++j)
      for(int i = j + 1; i < S.Height(); ++i)
        if(mpf_cmp(S.GetLocalCRef(i, j).gmp_float.get_mpf_t(),
                   S.GetLocalCRef(j, i).gmp_float.get_mpf_t())
           != 0)
          ++count;
    return count;
  }

  // count_asymmetric on the grid's ranks, the same on every rank, so that a
  // failed check fails on every rank and none waits in a later collective
  int count_asymmetric_on_grid(const El::DistMatrix<El::BigFloat> &D,
                               const bool in_grid)
  {
    const int count = count_asymmetric(D);
    return El::mpi::AllReduce(in_grid ? count : 0, El::mpi::MAX,
                              El::mpi::COMM_WORLD);
  }
}

TEST_CASE("symmetric_update")
{
  // at the unit tests' precision (768 bits): El sets the precision once per process
  const mp_bitcnt_t precision = El::gmp::Precision();
  const int grid_size = GENERATE(1, 2, 3, 4, 6);
  const int n = GENERATE(17, 160);
  // ranks [0, grid_size) form one grid, as SDPB's block groups do; every
  // rank takes the same sections, so collectives match
  const int rank = El::mpi::Rank();
  const bool in_grid = rank < grid_size;
  El::mpi::Comm comm;
  El::mpi::Split(El::mpi::COMM_WORLD, in_grid ? 0 : 1, rank, comm);
  {
    El::Grid grid(comm);
    Block_Diagonal_Matrix M({size_t(n)}, {0}, grid);
    auto &block = M.blocks.at(0);
    DYNAMIC_SECTION("precision=" << precision << " grid=" << grid_size
                                 << " n=" << n)
    {
      SECTION("symmetrize")
      {
        set_from_global(block, random_global(n, 1205 + n, 70, false));
        M.symmetrize();
        CAPTURE(grid.Height(), grid.Width());
        REQUIRE(count_asymmetric_on_grid(block, in_grid) == 0);
      }
      SECTION("MakeSymmetric")
      {
        // the distributed MakeSymmetric copies its triangle exactly
        // (constraint_matrix_weighted_sum, the text loader)
        for(const auto uplo : {El::UpperOrLowerNS::LOWER,
                               El::UpperOrLowerNS::UPPER})
          {
            set_from_global(block, random_global(n, 31 + n, 70, false));
            El::MakeSymmetric(uplo, block);
            CAPTURE(grid.Height(), grid.Width(), uplo);
            REQUIRE(count_asymmetric_on_grid(block, in_grid) == 0);
          }
      }
      SECTION("Y += alpha dY")
      {
        // SDPB's chain (compute_search_direction.cxx, step.cxx)
        Block_Diagonal_Matrix Y({size_t(n)}, {0}, grid);
        set_from_global(Y.blocks.at(0), random_global(n, 7 + n, 70, true));
        REQUIRE(count_asymmetric(Y.blocks.at(0)) == 0);
        for(int row = 0; row < 5; ++row)
          {
            set_from_global(block, random_global(n, 100 * row + n, 70, false));
            M.symmetrize();
            M *= El::BigFloat(-1);
            M *= El::BigFloat("0.7313") / El::BigFloat(row + 1);
            Y += M;
          }
        CAPTURE(grid.Height(), grid.Width());
        REQUIRE(count_asymmetric_on_grid(Y.blocks.at(0), in_grid) == 0);
      }
    }
  }
  El::mpi::Free(comm);
}

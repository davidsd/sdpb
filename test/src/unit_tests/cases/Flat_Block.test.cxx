// Flat_Block, the
// flat storage of W = L^{-1} B. Round trips DistMatrix -> Flat_Block ->
// DistMatrix must give back every entry's _mp_size, _mp_exp and limbs, on
// grids of 1 to 4 ranks, with zero columns (dropped) and zero entries;
// submatrix copies must match El's LockedView of the round trip; the
// normalizer on Flat_Block_Matrix must give the Block_Matrix normalizer's
// norms, normalized and restored values bit for bit.
#include "catch2/catch_amalgamated.hpp"

#include "sdp_solve/Block_Matrix/Flat_Block_Matrix.hxx"
#include "sdp_solve/Block_Matrix/flat_gemv.hxx"
#include "sdp_solve/Block_Matrix/Flat_Matrix_Workspace.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/Matrix_Normalizer.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Shared_BigFloat_Array.hxx"
#include "sdpb_util/memory_estimates.hxx"
#include "unit_tests/util/util.hxx"

#include <El.hpp>

#include <algorithm>
#include <cstdlib>
#include <memory>

namespace
{
  // a, b: the same mpf, limb for limb
  bool same_mpf(const __mpf_struct &a, const __mpf_struct &b)
  {
    return a._mp_size == b._mp_size && (a._mp_size == 0 || a._mp_exp == b._mp_exp)
           && std::equal(a._mp_d, a._mp_d + std::abs(a._mp_size), b._mp_d);
  }
  bool same_entry(const El::BigFloat &a, const El::BigFloat &b)
  {
    return same_mpf(a.gmp_float.get_mpf_t()[0], b.gmp_float.get_mpf_t()[0]);
  }

  // Values of many sizes: random in (-1, 1) (all limbs), small integers (one
  // limb), powers of two of either sign (one limb, varied exponents),
  // products and quotients (full limbs, varied exponents), zeros; columns
  // j % 4 == 1 all zero, column 0 zero except its last row.
  El::BigFloat test_value(const int i, const int j, const int height)
  {
    if(j % 4 == 1)
      return El::BigFloat(0);
    if(j == 0)
      return i == height - 1 ? El::BigFloat(-3) : El::BigFloat(0);
    switch((i + 3 * j) % 8)
      {
      case 0: return El::BigFloat(0);
      case 1: return El::BigFloat(i - j);
      case 2: return El::BigFloat(1) << (i * 37 - j * 11);
      case 3: return -(El::BigFloat(1) >> (i * 13 + j));
      case 4:
        return Test_Util::random_bigfloat() * (El::BigFloat(1) << (5 * i));
      case 5: return Test_Util::random_bigfloat() / El::BigFloat(3 + i + j);
        case 6: {
          El::BigFloat value;
          auto x = value.gmp_float.get_mpf_t();
          const int n = x->_mp_prec + 1;
          x->_mp_size = (i % 2 ? -n : n);
          x->_mp_exp = 2 + i % 5;
          for(int k = 0; k < n; ++k)
            x->_mp_d[k] = ~(mp_limb_t(i + j + k) * 31);
          return value;
        }
      default: return Test_Util::random_bigfloat();
      }
  }
}

// Alternate between out-of-line and ordinary exponents on the same slot.
// A neighbouring slot must retain its own exponent through those writes.
TEST_CASE("Flat_Values keeps GMP exponents outside the packed header")
{
  if constexpr(std::numeric_limits<mp_exp_t>::digits > 31)
    {
      Flat_Values values;
      values.resize(2);
      El::BigFloat x(-7);
      auto number = x.gmp_float.get_mpf_t();
      const mp_exp_t high = mp_exp_t(INT32_MAX) + 1L;
      const mp_exp_t low = mp_exp_t(INT32_MIN) - 1L;
      number->_mp_exp = high;
      values.store(1, number);
      for(const auto exponent : {low, mp_exp_t(INT32_MIN), mp_exp_t(-1),
                                 mp_exp_t(INT32_MAX), high})
        {
          number->_mp_exp = exponent;
          values.store(0, number);
          REQUIRE(same_mpf(*number, values.view(0)));
          REQUIRE(values.view(1)._mp_exp == high);
        }
    }
}

TEST_CASE("Flat_Block")
{
  const int world = El::mpi::Size(El::mpi::COMM_WORLD);
  const int rank = El::mpi::Rank(El::mpi::COMM_WORLD);
  for(int grid_size = 1; grid_size <= std::min(4, world); ++grid_size)
    for(const int height : {1, 7, 23})
      for(const int width : {1, 6, 17})
        for(const int col_align : {0, 1})
          DYNAMIC_SECTION("grid_size=" << grid_size << " height=" << height
                                       << " width=" << width
                                       << " align=" << col_align)
          {
            // the first grid_size ranks of the world, the rest on their own
            El::mpi::Comm comm;
            El::mpi::Split(El::mpi::COMM_WORLD, rank < grid_size ? 0 : 1,
                           rank, comm);
            {
              const El::Grid grid(comm);
              El::DistMatrix<El::BigFloat> M(grid);
              M.Align(col_align % grid.Height(), col_align % grid.Width());
              M.Resize(height, width);
              for(int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
                for(int jLoc = 0; jLoc < M.LocalWidth(); ++jLoc)
                  M.SetLocal(iLoc, jLoc,
                             test_value(M.GlobalRow(iLoc), M.GlobalCol(jLoc),
                                        height));

              const Flat_Block F(M);
              REQUIRE(F.Height() == M.Height());
              REQUIRE(F.Width() == M.Width());
              REQUIRE(F.LocalHeight() == M.LocalHeight());
              REQUIRE(F.LocalWidth() == M.LocalWidth());
              REQUIRE(F.ColShift() == M.ColShift());
              REQUIRE(F.RowShift() == M.RowShift());
              El::Int kept = 0;
              for(int jLoc = 0; jLoc < M.LocalWidth(); ++jLoc)
                {
                  REQUIRE(F.GlobalCol(jLoc) == M.GlobalCol(jLoc));
                  REQUIRE(F.IsLocalCol(M.GlobalCol(jLoc)));
                  REQUIRE(F.LocalCol(M.GlobalCol(jLoc)) == jLoc);
                  bool nonzero = false;
                  for(int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
                    nonzero = nonzero
                              || M.GetLocalCRef(iLoc, jLoc) != El::BigFloat(0);
                  REQUIRE(F.kept_column(jLoc) == nonzero);
                  kept += nonzero;
                }
              REQUIRE(F.num_kept_columns() == kept);
              for(int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
                REQUIRE(F.GlobalRow(iLoc) == M.GlobalRow(iLoc));

              // every entry, as a view, and as a BigFloat
              El::BigFloat x;
              for(int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
                for(int jLoc = 0; jLoc < M.LocalWidth(); ++jLoc)
                  {
                    CAPTURE(iLoc, jLoc);
                    const auto &m = M.GetLocalCRef(iLoc, jLoc);
                    REQUIRE(same_mpf(F.view(iLoc, jLoc),
                                     m.gmp_float.get_mpf_t()[0]));
                    REQUIRE(F.sign(iLoc, jLoc)
                            == mpf_sgn(m.gmp_float.get_mpf_t()));
                    F.get(iLoc, jLoc, x);
                    REQUIRE(same_entry(x, m));
                    REQUIRE(x == m);
                  }

              // round trip: the same distribution and entries
              El::DistMatrix<El::BigFloat> R;
              F.to_dist(R);
              REQUIRE(&R.Grid() == &M.Grid());
              REQUIRE(R.ColAlign() == M.ColAlign());
              REQUIRE(R.RowAlign() == M.RowAlign());
              REQUIRE(R.Root() == M.Root());
              REQUIRE(R.LocalHeight() == M.LocalHeight());
              REQUIRE(R.LocalWidth() == M.LocalWidth());
              for(int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
                for(int jLoc = 0; jLoc < M.LocalWidth(); ++jLoc)
                  {
                    CAPTURE(iLoc, jLoc);
                    REQUIRE(same_entry(R.GetLocalCRef(iLoc, jLoc),
                                       M.GetLocalCRef(iLoc, jLoc)));
                  }
              // ... and again from the copy
              const Flat_Block F2(R);
              El::DistMatrix<El::BigFloat> R2;
              F2.to_dist(R2);
              for(int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
                for(int jLoc = 0; jLoc < M.LocalWidth(); ++jLoc)
                  REQUIRE(same_entry(R2.GetLocalCRef(iLoc, jLoc),
                                     M.GetLocalCRef(iLoc, jLoc)));

              // submatrices: as El's LockedView of M
              for(const int i0 : {0, 1, height / 2})
                for(const int j0 : {0, 1, width / 3})
                  {
                    const int i1 = std::min(height, i0 + 1 + height / 2);
                    const int j1 = std::min(width, j0 + 2 + width / 2);
                    if(i0 >= i1 || j0 >= j1)
                      continue;
                    CAPTURE(i0, i1, j0, j1);
                    El::DistMatrix<El::BigFloat> V;
                    El::LockedView(V, M, El::Range<El::Int>(i0, i1),
                                   El::Range<El::Int>(j0, j1));
                    El::DistMatrix<El::BigFloat> S;
                    F.to_dist(S, El::Range<El::Int>(i0, i1),
                              El::Range<El::Int>(j0, j1));
                    REQUIRE(S.Height() == V.Height());
                    REQUIRE(S.Width() == V.Width());
                    REQUIRE(S.ColAlign() == V.ColAlign());
                    REQUIRE(S.RowAlign() == V.RowAlign());
                    REQUIRE(S.ColShift() == V.ColShift());
                    REQUIRE(S.RowShift() == V.RowShift());
                    REQUIRE(S.LocalHeight() == V.LocalHeight());
                    REQUIRE(S.LocalWidth() == V.LocalWidth());
                    for(int iLoc = 0; iLoc < S.LocalHeight(); ++iLoc)
                      for(int jLoc = 0; jLoc < S.LocalWidth(); ++jLoc)
                        REQUIRE(same_entry(S.GetLocalCRef(iLoc, jLoc),
                                           V.GetLocalCRef(iLoc, jLoc)));
                    // and a [STAR,VR] copy of each, as the syrk's residue
                    // fill makes (collective over the grid)
                    El::DistMatrix<El::BigFloat, El::STAR, El::VR> SV(S),
                      VV(V);
                    for(int iLoc = 0; iLoc < SV.LocalHeight(); ++iLoc)
                      for(int jLoc = 0; jLoc < SV.LocalWidth(); ++jLoc)
                        REQUIRE(same_entry(SV.GetLocalCRef(iLoc, jLoc),
                                           VV.GetLocalCRef(iLoc, jLoc)));
                  }

              // bytes: (1 + limbs) per stored entry
              const size_t record_bytes
                = sizeof(mp_limb_t) * (1 + Flat_Block::value_limbs());
              REQUIRE(F.allocated_bytes()
                      >= record_bytes * size_t(kept) * M.LocalHeight());
              REQUIRE(F.allocated_bytes()
                      <= record_bytes * size_t(kept) * M.LocalHeight()
                           + sizeof(Flat_Block)
                           + sizeof(int) * size_t(M.LocalWidth()));
            }
            El::mpi::Free(comm);
          }
}

TEST_CASE("Flat_Matrix_Workspace uses the flat limbs for reading and writing")
{
  const El::Grid grid(El::mpi::COMM_WORLD);
  El::DistMatrix<El::BigFloat> control(grid);
  control.Align(grid.Height() - 1, grid.Width() - 1);
  control.Resize(13, 9);
  for(El::Int j = 0; j < control.LocalWidth(); ++j)
    for(El::Int i = 0; i < control.LocalHeight(); ++i)
      control.SetLocal(
        i, j, test_value(control.GlobalRow(i), control.GlobalCol(j), 13));
  const Flat_Block source(control);
  Flat_Matrix_Workspace workspace;
  const auto &panel = workspace.read(source, El::IR(2, 11), El::IR(1, 8));
  for(El::Int j = 0; j < panel.LocalWidth(); ++j)
    for(El::Int i = 0; i < panel.LocalHeight(); ++i)
      {
        const auto entry
          = source.view(source.LocalRow(2 + panel.GlobalRow(i)),
                        source.LocalCol(1 + panel.GlobalCol(j)));
        const auto actual = panel.GetLocalCRef(i, j).gmp_float.get_mpf_t();
        REQUIRE(actual->_mp_d == entry._mp_d);
        REQUIRE(same_mpf(*actual, entry));
      }

  Flat_Block target;
  std::vector<char> keep(9, true);
  keep[1] = keep[5] = false;
  target.zeros(control, 13, 9, &keep);
  workspace.write(target, [&](auto &view) {
    view = control;
    for(El::Int j = 0; j < view.LocalWidth(); ++j)
      if(target.kept_column(j))
        for(El::Int i = 0; i < view.LocalHeight(); ++i)
          REQUIRE(view.GetLocalCRef(i, j).gmp_float.get_mpf_t()->_mp_d
                  == target.view(i, j)._mp_d);
    view *= El::BigFloat(3);
  });
  control *= El::BigFloat(3);
  for(El::Int j = 0; j < control.LocalWidth(); ++j)
    for(El::Int i = 0; i < control.LocalHeight(); ++i)
      REQUIRE(same_mpf(target.view(i, j),
                       *control.GetLocalCRef(i, j).gmp_float.get_mpf_t()));
}

// a block whose records are
// another array's (W of a block in the Trsm_Pool). With the same writes it
// must hold what a block with its own records holds, with the limbs at the
// entry's global place in the array, in Shared_BigFloat_Array's layout. No
// collective inside: each rank's array is its own (the pool's is shared, but
// every rank touches only its own entries here).
TEST_CASE("Flat_Block in shared records")
{
  const El::Grid grid(El::mpi::COMM_WORLD);
  const int height = 13, width = 9;
  El::DistMatrix<El::BigFloat> control(grid);
  control.Align(grid.Height() - 1, 0);
  control.Resize(height, width);
  for(El::Int j = 0; j < control.LocalWidth(); ++j)
    for(El::Int i = 0; i < control.LocalHeight(); ++i)
      control.SetLocal(
        i, j, test_value(control.GlobalRow(i), control.GlobalCol(j), height));
  std::vector<char> keep(width, true);
  keep[1] = keep[5] = false;
  const size_t record = Shared_BigFloat_Array::record_limbs();
  REQUIRE(record == 2 + size_t(Flat_Block::value_limbs()));
  // another iteration's values in the records: zeros() must clear them
  std::vector<mp_limb_t> records(record * height * width, ~mp_limb_t(0));
  Flat_Block own, shared;
  own.zeros(control, height, width, &keep);
  shared.zeros(control, height, width, &keep, records.data());
  REQUIRE(shared.shared_records());
  REQUIRE(!own.shared_records());
  REQUIRE(shared.num_kept_columns() == own.num_kept_columns());
  REQUIRE((shared.allocated_bytes() < own.allocated_bytes()
           || own.num_kept_columns() == 0 || control.LocalHeight() == 0));
  for(El::Int j = 0; j < control.LocalWidth(); ++j)
    for(El::Int i = 0; i < control.LocalHeight(); ++i)
      REQUIRE(shared.sign(i, j) == 0);
  // update() (initialize_rhs), then a workspace write (the solve), then
  // update() again (normalization)
  for(Flat_Block *F : {&own, &shared})
    {
      for(El::Int j = 0; j < control.LocalWidth(); ++j)
        if(F->kept_column(j))
          for(El::Int i = 0; i < control.LocalHeight(); ++i)
            F->update(i, j, [&](mpf_ptr x) {
              mpf_set(x, control.GetLocalCRef(i, j).gmp_float.get_mpf_t());
            });
      Flat_Matrix_Workspace workspace;
      workspace.write(*F, [&](auto &view) { view *= El::BigFloat(-3); });
      for(El::Int j = 0; j < control.LocalWidth(); ++j)
        if(F->kept_column(j))
          for(El::Int i = 0; i < control.LocalHeight(); ++i)
            F->update(i, j, [](mpf_ptr x) { mpf_div_ui(x, x, 7); });
    }
  Shared_BigFloat_Array array(Shared_BigFloat_Array::Attach(), records.data());
  for(El::Int j = 0; j < control.LocalWidth(); ++j)
    for(El::Int i = 0; i < control.LocalHeight(); ++i)
      {
        CAPTURE(i, j);
        const auto a = own.view(i, j), b = shared.view(i, j);
        REQUIRE(same_mpf(a, b));
        if(!shared.kept_column(j))
          continue;
        const size_t index = size_t(control.GlobalRow(i))
                             + size_t(control.GlobalCol(j)) * height;
        const auto r = array.view(index);
        REQUIRE(r._mp_d == b._mp_d);
        REQUIRE(same_mpf(r, a));
        El::BigFloat x, y;
        own.get(i, j, x);
        shared.get(i, j, y);
        REQUIRE(same_entry(x, y));
      }
  El::DistMatrix<El::BigFloat> R_own, R_shared;
  own.to_dist(R_own);
  shared.to_dist(R_shared);
  for(El::Int j = 0; j < R_own.LocalWidth(); ++j)
    for(El::Int i = 0; i < R_own.LocalHeight(); ++i)
      REQUIRE(same_entry(R_own.GetLocalCRef(i, j), R_shared.GetLocalCRef(i, j)));
}

TEST_CASE("Flat_Block_Matrix_Normalizer")
{
  const int bits = El::gmp::Precision();
  for(const int width : {1, 9, 30})
    DYNAMIC_SECTION("width=" << width)
    {
      // blocks on the default grid (all ranks), as SDPB's W blocks on
      // their group's grid
      Block_Matrix P({}, width, {}, El::Grid::Default());
      for(const int height : {3, 11, 1, 20})
        {
          El::DistMatrix<El::BigFloat> block(height, width);
          for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
            for(int jLoc = 0; jLoc < block.LocalWidth(); ++jLoc)
              block.SetLocal(iLoc, jLoc,
                             test_value(block.GlobalRow(iLoc),
                                        block.GlobalCol(jLoc), height));
          P.blocks.push_back(block);
        }
      Flat_Block_Matrix F;
      F.width = width;
      for(const auto &block : P.blocks)
        F.blocks.emplace_back(block);

      const auto check = [&](const char *what) {
        INFO(what);
        for(size_t b = 0; b < P.blocks.size(); ++b)
          {
            El::DistMatrix<El::BigFloat> R;
            F.blocks[b].to_dist(R);
            for(int iLoc = 0; iLoc < R.LocalHeight(); ++iLoc)
              for(int jLoc = 0; jLoc < R.LocalWidth(); ++jLoc)
                {
                  CAPTURE(b, iLoc, jLoc);
                  REQUIRE(same_entry(R.GetLocalCRef(iLoc, jLoc),
                                     P.blocks[b].GetLocalCRef(iLoc, jLoc)));
                }
          }
      };
      const auto normalizer_P
        = normalize_and_shift<Matrix_Normalization_Kind::COLUMNS>(
          P, bits, El::mpi::COMM_WORLD);
      const auto normalizer_F
        = normalize_and_shift<Matrix_Normalization_Kind::COLUMNS>(
          F, bits, El::mpi::COMM_WORLD);
      REQUIRE(normalizer_P.norms.size() == normalizer_F.norms.size());
      for(size_t j = 0; j < normalizer_P.norms.size(); ++j)
        {
          CAPTURE(j);
          REQUIRE(same_entry(normalizer_P.norms[j], normalizer_F.norms[j]));
        }
      check("normalized");
      normalizer_P.restore(P);
      normalizer_F.restore(F);
      check("restored");
    }
}

// The Schur solve's Gemv on flat W (flat_gemv.hxx) must give
// El::Gemv's y bit for bit, on distributed grids, both orientations,
// alpha = +-1, beta = 1, W with dropped columns and zero entries.
TEST_CASE("flat_gemv")
{
  const auto comm = El::mpi::COMM_WORLD;
  {
    const El::Grid grid(comm);
    for(const int height : {1, 9, 31})
      for(const int width : {1, 7, 20})
        for(const int sign : {-1, 1})
          DYNAMIC_SECTION("height=" << height << " width=" << width
                                    << " alpha=" << sign)
          {
            El::DistMatrix<El::BigFloat> W(grid);
            W.Align(grid.Height()-1, grid.Width()-1);
            W.Resize(height, width);
            for(int i = 0; i < W.LocalHeight(); ++i)
              for(int j = 0; j < W.LocalWidth(); ++j)
                W.SetLocal(i, j, test_value(W.GlobalRow(i), W.GlobalCol(j), height));
            const Flat_Block F(W);
            const El::BigFloat alpha(sign);
            const auto random_vector = [&](const int n) {
              El::DistMatrix<El::BigFloat> v(n, 1, grid);
              for(int i = 0; v.LocalWidth() && i < v.LocalHeight(); ++i)
                v.SetLocal(i, 0,
                           v.GlobalRow(i) % 5 == 3 ? El::BigFloat(0)
                                      : Test_Util::random_bigfloat()
                                          * (El::BigFloat(1) << (3 * v.GlobalRow(i))));
              return v;
            };
            const auto same_vectors
              = [&](const El::DistMatrix<El::BigFloat> &a,
                    const El::DistMatrix<El::BigFloat> &b) {
                  REQUIRE(a.LocalHeight() == b.LocalHeight());
                  for(int i = 0; a.LocalWidth() && i < a.LocalHeight(); ++i)
                    {
                      CAPTURE(i);
                      REQUIRE(same_entry(a.GetLocalCRef(i, 0),
                                         b.GetLocalCRef(i, 0)));
                    }
                };
            {
              // y := alpha W^T x + y
              const auto x = random_vector(height);
              auto y_el = random_vector(width);
              auto y_flat = y_el;
              El::Gemv(El::TRANSPOSE, alpha, W, x, El::BigFloat(1), y_el);
              flat_gemv::transpose(F, alpha, x, y_flat);
              same_vectors(y_el, y_flat);
            }
            {
              // y := alpha W x + y
              const auto x = random_vector(width);
              auto y_el = random_vector(height);
              auto y_flat = y_el;
              El::Gemv(El::NORMAL, alpha, W, x, El::BigFloat(1), y_el);
              flat_gemv::normal(F, alpha, x, y_flat);
              same_vectors(y_el, y_flat);
            }
          }
  }
}

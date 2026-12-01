#include "Q_Solve_Cache.hxx"
#include "sdp_solve/Block_Matrix/Flat_Matrix_Workspace.hxx"

#include "sdp_solve/SDP_Solver/run/multimodular/Node_Diag_Exchange.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <memory>
#include <optional>

using namespace El;
using F = BigFloat;

namespace
{
  template <class M> struct Panel;
  template <> struct Panel<Flat_Block>
  {
    Flat_Matrix_Workspace reader;
    const DistMatrix<F> &read(const Flat_Block &U, Range<Int> I, Range<Int> J)
    { return reader.read(U, I, J); }
  };
  template <> struct Panel<DistMatrix<F>>
  {
    DistMatrix<F> view;
    const DistMatrix<F> &
    read(const DistMatrix<F> &U, Range<Int> I, Range<Int> J)
    {
      LockedView(view, U, I, J);
      return view;
    }
  };

  template <class Matrix> DistMatrix<F> shape(const Matrix &U)
  {
    DistMatrix<F> result(U.Grid());
    result.SetRoot(U.Root());
    result.Align(U.ColAlign(), U.RowAlign());
    return result;
  }

  // El's trsv::UT (src/blas_like/level2/Trsv/UT.hpp), x.Width() == 1
  // branch, with U11_STAR_STAR = U11 replaced by the kept copy.
  template <class M>
  void trsv_ut(const Orientation orientation, const M &U, DistMatrix<F> &x,
               const std::vector<Matrix<F>> &blocks)
  {
    const Int m = U.Height();
    const Int bsize = Blocksize();
    const Grid &g = U.Grid();

    Panel<M> panel;
    DistMatrix<F> x1(g);
    DistMatrix<F, STAR, STAR> x1_STAR_STAR(g);

    DistMatrix<F, MC, STAR> x1_MC_STAR(g);
    DistMatrix<F, MR, MC> z1_MR_MC(g);
    DistMatrix<F, MR, STAR> z_MR_STAR(g);
    DistMatrix<F, MR, STAR> z1_MR_STAR(g), z2_MR_STAR(g);

    z_MR_STAR.AlignWith(shape(U));
    z_MR_STAR.Resize(m, 1);
    Zero(z_MR_STAR);

    for(Int k = 0; k < m; k += bsize)
      {
        const Int nb = Min(bsize, m - k);

        const auto &U12 = panel.read(U, IR(k, k + nb), IR(k + nb, m));

        View(x1, x, IR(k, k + nb), ALL);

        View(z1_MR_STAR, z_MR_STAR, IR(k, k + nb), ALL);
        View(z2_MR_STAR, z_MR_STAR, IR(k + nb, m), ALL);

        if(k != 0)
          {
            Contract(z1_MR_STAR, z1_MR_MC);
            x1 += z1_MR_MC;
          }

        x1_STAR_STAR = x1;
        Trsv(UPPER, orientation, NON_UNIT, blocks.at(k / bsize),
             x1_STAR_STAR.Matrix());
        x1 = x1_STAR_STAR;

        x1_MC_STAR.AlignWith(U12);
        x1_MC_STAR = x1_STAR_STAR;
        LocalGemv(orientation, F(-1), U12, x1_MC_STAR, F(1), z2_MR_STAR);
      }
  }

  // El's trsv::UN (src/blas_like/level2/Trsv/UN.hpp), x.Width() == 1
  // branch, with U11_STAR_STAR = U11 replaced by the kept copy.
  template <class M>
  void
  trsv_un(const M &U, DistMatrix<F> &x, const std::vector<Matrix<F>> &blocks)
  {
    const Int m = U.Height();
    const Int bsize = Blocksize();
    const Int kLast = LastOffset(m, bsize);
    const Grid &g = U.Grid();

    Panel<M> panel;
    DistMatrix<F> x1(g);
    DistMatrix<F, STAR, STAR> x1_STAR_STAR(g);

    DistMatrix<F, MR, STAR> x1_MR_STAR(g);
    DistMatrix<F, MC, STAR> z_MC_STAR(g);
    DistMatrix<F, MC, STAR> z0_MC_STAR(g), z1_MC_STAR(g);

    z_MC_STAR.AlignWith(shape(U));
    z_MC_STAR.Resize(m, 1);
    Zero(z_MC_STAR);

    for(Int k = kLast; k >= 0; k -= bsize)
      {
        const Int nb = Min(bsize, m - k);

        const auto &U01 = panel.read(U, IR(0, k), IR(k, k + nb));

        View(x1, x, IR(k, k + nb), ALL);

        View(z0_MC_STAR, z_MC_STAR, IR(0, k), ALL);
        View(z1_MC_STAR, z_MC_STAR, IR(k, k + nb), ALL);

        if(k + nb != m)
          AxpyContract(F(1), z1_MC_STAR, x1);

        x1_STAR_STAR = x1;
        Trsv(UPPER, NORMAL, NON_UNIT, blocks.at(k / bsize),
             x1_STAR_STAR.Matrix());
        x1 = x1_STAR_STAR;

        x1_MR_STAR.AlignWith(U01);
        x1_MR_STAR = x1_STAR_STAR;
        LocalGemv(NORMAL, F(-1), U01, x1_MR_STAR, F(1), z0_MC_STAR);
      }
  }
}

Q_Solve_Cache::Q_Solve_Cache(const bool node_shared_copies)
    : node_shared(node_shared_copies)
{}

template <class M> void Q_Solve_Cache::build_blocks(const M &U, Timers *timers)
{
  std::optional<Scoped_Timer> timer;
  if(timers != nullptr)
    timer.emplace(*timers, "Q_solve_cache_build");

  const Int m = U.Height();
  const Int bsize = Blocksize();
  blocks.clear();
  blocks.reserve((m + bsize - 1) / bsize);
  std::unique_ptr<Node_Diag_Exchange> exchange;
  if(node_shared && m > 0)
    exchange = std::make_unique<Node_Diag_Exchange>(
      U.Grid(), size_t(Min(bsize, m)) * size_t(Min(bsize, m)));
  Panel<M> panel;
  DistMatrix<F, STAR, STAR> U11_STAR_STAR(U.Grid());
  for(Int k = 0; k < m; k += bsize)
    {
      const Int nb = Min(bsize, m - k);
      const auto &U11 = panel.read(U, IR(k, k + nb), IR(k, k + nb));
      if(exchange)
        exchange->all_gather(U11, U11_STAR_STAR);
      else
        U11_STAR_STAR = U11;
      blocks.emplace_back(U11_STAR_STAR.LockedMatrix());
    }
}

void Q_Solve_Cache::build(const DistMatrix<F> &U, Timers *timers)
{
  build_blocks(U, timers);
  flat_factor = nullptr;
  U_buffer = U.LockedBuffer();
  U_height = U.Height();
}

void Q_Solve_Cache::solve(const DistMatrix<F> &U, DistMatrix<F> &x,
                          Timers *timers)
{
  ASSERT_EQUAL(x.Width(), 1);
  if(U_height != U.Height() || U_buffer != U.LockedBuffer())
    build(U, timers);
  apply(U, x);
}

void Q_Solve_Cache::solve(const Flat_Block &U, DistMatrix<F> &x,
                          Timers *timers)
{
  ASSERT_EQUAL(x.Width(), 1);
  if(flat_factor != &U)
    {
      build_blocks(U, timers);
      flat_factor = &U;
      U_height = -1;
    }
  apply(U, x);
}

template <class M> void Q_Solve_Cache::apply(const M &U, DistMatrix<F> &x)
{
  // El::cholesky::SolveAfter(UPPER, NORMAL, U, x): Trsm(LEFT, UPPER,
  // ADJOINT, NON_UNIT, 1, U, x), then Trsm(LEFT, UPPER, NORMAL, ...); each
  // Trsm scales x by alpha = 1 and calls Trsv for one right-hand side.
  x *= F(1);
  trsv_ut(ADJOINT, U, x, blocks);
  x *= F(1);
  trsv_un(U, x, blocks);
}

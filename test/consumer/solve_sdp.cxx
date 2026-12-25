// Uses the installed SDPB library: solves an SDP made in memory by solve(),
// then the same SDP with another constant, starting from the first result.
//   solve_sdp
// The SDP: maximize constant + y, such that the matrix
//   1 y
//   y 1
// is positive semidefinite. Its solution is y = 1.
// All ranks share its only block, and make it together.

#include <sdpb/sdp_solve/SDP_Source.hxx>
#include <sdpb/sdpb_util/Environment.hxx>
#include <sdpb/solve/solve.hxx>

#include <El.hpp>

#include <cstddef>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace
{
class Matrix_Source final : public Sdpb::SDP_Source
{
public:
  explicit Matrix_Source(const int constant) : constant(constant) {}

  [[nodiscard]] std::vector<Sdpb::SDP_Block_Size> block_sizes() const override
  {
    // A 2x2 matrix of constants: one sample point is enough
    return {{2, 1}};
  }

  [[nodiscard]] Sdpb::SDP_Objective objective() const override
  {
    Sdpb::SDP_Objective result;
    result.constant = El::BigFloat(constant);
    result.b = {El::BigFloat(1)};
    return result;
  }

  [[nodiscard]] Sdpb::SDP_Block
  read_block(const size_t /*i*/, const El::mpi::Comm &comm) const override
  {
    group_size = comm.Size();
    // The matrix is c - B y. Its elements (0,0), (0,1), (1,1) are the rows of
    // c and B. Row p is made on rank p % group_size, rank 0 gets the sum.
    const std::vector<int> c{1, 0, 1}, B{0, -1, 0};
    std::vector<El::BigFloat> rows(6, El::BigFloat(0));
    for(size_t p = comm.Rank(); p < 3; p += group_size)
      {
        rows.at(p) = El::BigFloat(c.at(p));
        rows.at(3 + p) = El::BigFloat(B.at(p));
      }
    El::mpi::Reduce(rows.data(), static_cast<int>(rows.size()), El::mpi::SUM,
                    0, comm);

    Sdpb::SDP_Block block;
    block.c.assign(rows.begin(), rows.begin() + 3);
    block.B.Resize(3, 1);
    for(int p = 0; p < 3; ++p)
      block.B.Set(p, 0, rows.at(3 + p));
    El::Ones(block.bilinear_bases[0], 1, 1);
    return block;
  }

  mutable int group_size = 0;

private:
  int constant;
};

// Whether the solver found the solution; if not, prints what it found
bool check(const std::string &name, const Sdpb::Solution &solution,
           const int constant)
{
  const El::BigFloat epsilon(1e-20);
  const bool good
    = solution.terminate_reason
        == Sdpb::SDP_Solver_Terminate_Reason::PrimalDualOptimal
      && solution.y.size() == 1
      && El::Abs(solution.y.at(0) - El::BigFloat(1)) < epsilon
      && El::Abs(solution.dual_objective - El::BigFloat(constant + 1))
           < epsilon
      && solution.block_indices() == std::vector<size_t>{0}
      && solution.Y(0, 0).Height() == 2;
  if(!good)
    std::cerr << "solve_sdp: " << name << ": " << solution.terminate_reason
              << ", dualObjective = " << solution.dual_objective
              << ", expected y = 1, dualObjective = " << constant + 1 << "\n";
  return good;
}

int run(const Sdpb::Environment &env)
{
  Sdpb::SDPB_Parameters parameters(env);
  parameters.verbosity = Sdpb::Verbosity::none;
  parameters.solver.precision = 256;
  Sdpb::Environment::set_precision(parameters.solver.precision);

  const Matrix_Source first_source(3);
  const auto first = Sdpb::solve(env, first_source, parameters);
  // Only the constant differs, so that the converged solution is a good start.
  // For other changes, see the warm start in docs/Library.md.
  const Matrix_Source second_source(5);
  const auto second = Sdpb::solve(env, second_source, parameters, &first);

  int good = check("first solve", first, 3) && check("warm start", second, 5);
  if(second.num_iterations >= first.num_iterations)
    {
      std::cerr << "solve_sdp: the warm start took " << second.num_iterations
                << " iterations, the first solve " << first.num_iterations
                << "\n";
      good = 0;
    }
  if(first_source.group_size != El::mpi::Size())
    {
      std::cerr << "solve_sdp: the block was made by "
                << first_source.group_size << " ranks of " << El::mpi::Size()
                << "\n";
      good = 0;
    }
  good = El::mpi::AllReduce(good, El::mpi::MIN, El::mpi::COMM_WORLD);
  if(good != 0 && El::mpi::Rank() == 0)
    std::cout << "solve_sdp: solved on " << El::mpi::Size() << " ranks in "
              << first.num_iterations << " iterations, then in "
              << second.num_iterations << " from the first result\n";
  return good != 0 ? 0 : 1;
}
}

int main(int argc, char **argv)
{
  const Sdpb::Environment env(argc, argv);
  try
    {
      return run(env);
    }
  catch(const std::exception &e)
    {
      std::cerr << "solve_sdp: " << e.what() << "\n" << std::flush;
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  return 1;
}

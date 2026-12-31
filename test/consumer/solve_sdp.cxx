// Uses the installed SDPB library: solves an SDP made in memory by solve(),
// then the same SDP with another constant, starting from the first result.
//   solve_sdp
// The SDP: maximize constant + y, such that the matrix
//   1 y
//   y 1
// is positive semidefinite. Its solution is y = 1.
// Several processes need two processors each.

#include <sdpb/sdp_solve/SDP_Source.hxx>
#include <sdpb/sdpb_util/Environment.hxx>
#include <sdpb/solve/solve.hxx>

#include <cstddef>
#include <exception>
#include <iostream>
#include <string>
#include <utility>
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
    result.constant = Sdpb::BigFloat(constant);
    result.b = {Sdpb::BigFloat(1)};
    return result;
  }

  // Only one process makes the block
  [[nodiscard]] Sdpb::SDP_Block read_block(const size_t /*i*/) const override
  {
    // The matrix is c - B y. Its elements (0,0), (0,1), (1,1) are the rows of
    // c and B.
    Sdpb::SDP_Block block;
    block.c = {Sdpb::BigFloat(1), Sdpb::BigFloat(0), Sdpb::BigFloat(1)};
    block.B = Sdpb::Matrix(3, 1);
    block.B.Set(0, 0, Sdpb::BigFloat(0));
    block.B.Set(1, 0, Sdpb::BigFloat(-1));
    block.B.Set(2, 0, Sdpb::BigFloat(0));
    block.bilinear_bases[0] = Sdpb::Matrix(1, 1);
    block.bilinear_bases[0].Set(0, 0, Sdpb::BigFloat(1));
    block.bilinear_bases[1] = Sdpb::Matrix(0, 1);
    return block;
  }

private:
  int constant;
};

// Whether the solver found the solution; if not, prints what it found
bool check(const std::string &name, const Sdpb::Solution &solution,
           const int constant)
{
  const Sdpb::BigFloat epsilon(1e-20);
  bool good
    = solution.terminate_reason
        == Sdpb::SDP_Solver_Terminate_Reason::PrimalDualOptimal
      && solution.y.size() == 1
      && Abs(solution.y.at(0) - Sdpb::BigFloat(1)) < epsilon
      && Abs(solution.dual_objective - Sdpb::BigFloat(constant + 1)) < epsilon;
  // On the process that has the block
  for(size_t i = 0; i < solution.block_indices().size(); ++i)
    good = good && solution.Y(i, 0).Height() == 2;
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

  auto first = Sdpb::solve(env, Matrix_Source(3), parameters);
  bool good = check("first solve", first, 3);
  const auto first_iterations = first.num_iterations;
  // Only the constant differs, so that the converged solution is a good start.
  // For other changes, see the warm start in docs/Library.md.
  const auto second
    = Sdpb::solve(env, Matrix_Source(5), parameters, std::move(first));
  good = check("warm start", second, 5) && good;
  if(second.num_iterations >= first_iterations)
    {
      std::cerr << "solve_sdp: the warm start took " << second.num_iterations
                << " iterations, the first solve " << first_iterations << "\n";
      good = false;
    }
  if(good && Sdpb::mpi::Rank() == 0)
    std::cout << "solve_sdp: solved in " << first_iterations
              << " iterations, then in " << second.num_iterations
              << " from the first result\n";
  return good ? 0 : 1;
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
      Sdpb::mpi::Abort(Sdpb::mpi::COMM_WORLD, 1);
    }
  return 1;
}

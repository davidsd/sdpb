# SDPB as a C++ library

`libsdpb` lets your own C++ programs use the code of SDPB's programs.
[Install.md](../Install.md#using-sdpb-as-a-library) explains how to install it and link to it.
The library is new: its interface may still change in any release.

This page is an overview. The details are in the comments of the headers.

## Contents

Headers are included as `<sdpb/...>`, and the code is in `namespace Sdpb`.

| Header | Content |
| --- | --- |
| `sdpb/pmp2sdp/pmp2sdp.hxx` | `pmp2sdp()`: read a polynomial matrix program (PMP), convert it and write the SDP, see [below](#converting-a-pmp-from-your-own-input) |
| `sdpb/pmp/Polynomial_Matrix_Program.hxx` | A PMP in memory |
| `sdpb/pmp_read/pmp_read.hxx` | Only read a PMP |
| `sdpb/pmp2sdp/Output_SDP/Output_SDP.hxx`, `sdpb/pmp2sdp/write_sdp.hxx` | Only convert a PMP in memory and write the SDP ([example](../test/consumer/pmp_to_sdp.cxx)) |
| `sdpb/solve/solve.hxx` | `solve()`: solve an SDP and return the solution, see [below](#solving-an-sdp) |
| `sdpb/solve/run_program.hxx` | `run_program()`: the `main()` of a program with `sdpb`'s command line and log ([`ope_oracle`](../apps/ope_oracle/main.cxx) uses it) |
| `sdpb/sdpb_util/Environment.hxx`, `sdpb/sdpb_util/Timers/Timers.hxx` | MPI, precision and timers, which every program needs |

For a PMP in memory, `Output_SDP(pmp, arguments, timers)` converts the blocks.
`Output_SDP::header(pmp, arguments)` computes only the header for a streaming
writer. Both calls are collective. An objective proportional to the normalization
has exactly zero coefficients for all the remaining variables.

## Converting a PMP from your own input

`pmp2sdp()` does what the `pmp2sdp` program does, with input that your program provides: files in a format of your
own, or blocks made in memory. Each input is a class derived from `PMP_Source`. This program converts a PMP with three
1x1 blocks, (1 + x^4, x^2 + i x^4) for i = 0, 1, 2:

```cpp
#include <sdpb/pmp2sdp/pmp2sdp.hxx>
#include <sdpb/sdpb_util/Environment.hxx>

class My_Source final : public Sdpb::PMP_Source
{
public:
  std::string name() const override { return "my source"; }
  size_t cost() const override { return 1; }
  Sdpb::PMP_Read_Result read(const Sdpb::mpi::Comm &comm) override
  {
    Sdpb::PMP_Read_Result result;
    result.objective = std::vector<Sdpb::BigFloat>{0, -1};
    result.normalization = std::vector<Sdpb::BigFloat>{1, 0};
    result.num_blocks = 3;
    for(size_t i = 0; i < result.num_blocks; ++i)
      if(owns(comm, i))
        {
          // The coefficients of 1, x, x^2, ...
          Sdpb::Polynomial p0, p1;
          p0.coefficients = {1, 0, 0, 0, 1};
          p1.coefficients = {0, 0, 1, 0, i};
          Sdpb::PMP_Block block;
          block.polynomials = Sdpb::Simple_Matrix<Sdpb::Polynomial_Vector>({{{p0, p1}}});
          result.blocks.emplace(i, std::move(block));
        }
    return result;
  }
};

int main(int argc, char **argv)
{
  Sdpb::Environment env(argc, argv);
  Sdpb::Pmp2sdp_Parameters parameters;
  parameters.precision = 400;
  parameters.output_path = "sdp";
  Sdpb::Environment::set_precision(parameters.precision);

  std::vector<std::unique_ptr<Sdpb::PMP_Source>> sources;
  sources.push_back(std::make_unique<My_Source>());
  Sdpb::Timers timers(env, parameters.verbosity);
  Sdpb::pmp2sdp(env, sources, parameters, timers);
}
```

- **Ranks.** Each source is read by a group of MPI ranks on one node, chosen by the sources' costs. Every rank of the
  group calls `read()` and returns the blocks it owns. To use several nodes, split the blocks into several sources.
- **Large blocks.** All ranks of the group can make a block together and send it to its owner,
  `PMP_Source::owner(comm, i)`.
- **Files.** `pmp_sources_from_files()` reads JSON, [CBOR](CBOR_parts.md), Mathematica, XML and NSV files as `pmp2sdp` does, and lets your
  program take the files in its own format.
- **Options.** `Pmp2sdp_Parameters::options()` gives `pmp2sdp`'s command-line options for your program.
- **Errors.** An exception may be thrown on some ranks only, while the others wait: end the program with `MPI_Abort`.

[test/consumer/pmp_source.cxx](../test/consumer/pmp_source.cxx) is a complete program with a
file format of its own, a block made by all ranks of the group, and `pmp2sdp`'s options.
See `sdpb/pmp_read/PMP_Source.hxx` for what a source must do, and for the other fields of a block.

## Solving an SDP

`solve()` does what the `sdpb` program does, and returns the solution. By default it writes no files. This program solves
the SDP that the program above has written, and prints y:

```cpp
#include <sdpb/solve/solve.hxx>

#include <iostream>

int main(int argc, char **argv)
{
  Sdpb::Environment env(argc, argv);
  Sdpb::SDPB_Parameters parameters(env);
  parameters.solver.precision = 400;
  parameters.verbosity = Sdpb::Verbosity::none;
  Sdpb::Environment::set_precision(parameters.solver.precision);

  const Sdpb::Solution solution = Sdpb::solve(env, "sdp", parameters);
  if(Sdpb::mpi::Rank() == 0)
    std::cout << solution.terminate_reason << "\ny = " << solution.y.at(0) << "\n";
}
```

- **Processes and threads.** `solve()` uses all processors that the process may use. Start one process per socket, or
  one for the whole computer, as for [`sdpb`](Usage.md#running-sdpb). Create the `Environment` before other
  threads start: it decides where the memory of the process is placed.
- **Result.** `Solution` has the terminate reason, the objectives, the errors and y on every process. Each block of x, X
  and Y is on the one process that it belongs to. Destroy the `Solution` before the `Environment`.
- **Files.** Set `out_directory`, `solver.checkpoint_in` and `solver.checkpoint_out` in `SDPB_Parameters` to use `sdpb`'s
  output files and checkpoints.
- **SDP in memory.** Derive a class from `SDP_Source` (`sdpb/sdp_solve/SDP_Source.hxx`) and pass it instead of the path.
  Each process is asked for its own blocks, one after the other.
- **Warm start.** Pass the solution of a similar SDP as the last argument:
  `solve(env, sdp, parameters, std::move(solution))`. `solve()` takes it over, so that the matrices aren't in memory
  twice. The SDP must have the same block sizes and the same number of variables, and the precision must be the same.
  The process owning each block must also match.
  For a changed SDP, don't start from a converged solution: the solve can take more iterations than without a warm
  start, or fail. Start from one with a large duality gap, e.g. of a solve with `solver.duality_gap_threshold = 1e-2`.
  You can change `solution.y` (for SDPA `solution.x`) before, in the same way on every process. For an SDP in a
  [working basis](Usage.md#conditioning-of-the-sdp) that is refused.
- **Precision.** If the solver needs more digits, `solve()` returns with the terminate reason `HigherPrecisionNeeded`. If
  `solver.checkpoint_out` is set, it also writes the
  [request that `sdpb` writes](Usage.md#retrying-a-solve-at-higher-precision).
- **SDPA format.** `Sdpa::solve()` solves an SDPA file, and returns an `Sdpa::Solution`.
- **SIGTERM.** With `Environment env(argc, argv, Sigterm_Handling::stop_solver)`, the solver stops at SIGTERM as `sdpb`
  does: `solve()` writes the checkpoint and returns, with the terminate reason `SIGTERM_Received`. If your program calls
  `solve()` in a loop, check `terminate_reason` and leave the loop: each later `solve()` would stop at once too.
- **Errors.** If a parameter or the SDP is wrong, all processes throw, and the program can go on. After any other
  exception, end the program with `MPI_Abort`.

[test/consumer/solve_sdp.cxx](../test/consumer/solve_sdp.cxx) is a complete program with an SDP in memory and a warm
start.

### Several solves with one SDP

`Loaded_SDP` (`sdpb/solve/Loaded_SDP.hxx`) reads an SDP once for several solves. Between them, your program can replace the
rows of a matrix of constants by linear combinations of them. For a constant symmetric matrix M with the
label `"ope"` in the input, the constraint M >= 0 then becomes R >= 0, and each upper-triangle entry of R is a
combination of the entries of M:

```cpp
  Sdpb::Loaded_SDP problem(env, "sdp", parameters);
  const auto block = problem.constant_block("ope");
  std::optional<Sdpb::Solution> previous;
  // One square matrix for each solve. Its rows and columns are the pairs (0,0), (0,1), (1,1), (0,2), ...
  for(const Sdpb::Matrix &coefficients : requests)
    {
      const auto scale_log2 = problem.combine_rows(block, coefficients);
      previous = Sdpb::solve(env, problem, parameters, std::move(previous));
      if(!Sdpb::solve_status(previous->terminate_reason).answered)
        break;
      // c - B y for the rows of M, and the primal matrix of R >= 0
      const auto [c_minus_By, X] = problem.values(block, previous.value());
    }
```

- `combine_rows()` always starts from the rows of the file, and multiplies the new ones by 2^`scale_log2`, so that they are about as
  large.
- Set `parameters.solver.checkpoint_in` only for the first solve: the later ones have a warm start.
- For another precision, make a new `Loaded_SDP`.
- For repeated solves with a working basis, rank zero keeps the nonzero matrix entries as exact integers times powers of two. Each solution is converted at the precision its normalization needs.

[`ope_oracle`](Usage.md#testing-ope-coefficients) is a program of this kind. It calls
`previous->prepare_for_next_ope_request()` after an answer to reuse the estimate of the bits needed
for the first search direction. Use it only when continuing the same scan, on all processes,
with the same SDP and only the OPE region changed. It has no effect at full direction precision.

## Converting and solving in one program

Create one `Environment` for both calls. Set the precision before each call
so the conversion and solve can use different precisions.

```cpp
  Sdpb::Environment env(argc, argv);
  Sdpb::Environment::set_precision(pmp2sdp_parameters.precision);
  Sdpb::pmp2sdp(env, sources, pmp2sdp_parameters, timers);
  Sdpb::Environment::set_precision(parameters.solver.precision);
  const Sdpb::Solution solution = Sdpb::solve(env, "sdp", parameters);
```

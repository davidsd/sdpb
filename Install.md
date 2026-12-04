This guide is for building SDPB.  To just run SDPB, it may be easier
to use [Docker](docs/Docker.md) or [Singularity](docs/Singularity.md).
In addition, there are [site specific
notes](docs/site_installs/Readme.md) for different HPC machines and also
for [Apple MacBooks](docs/site_installs/Apple_MacBook.md).

* [Requirements](#requirements)
* [Installation](#installation)
* [Building with CMake](#building-with-cmake)
* [Tests](#tests)
* [Getting Help](#getting-help)

# Requirements

SDPB requires

- A modern C++ compiler with C++ 17 support.  SDPB has been tested with
  GCC versions 8 through 12.

- An MPI implementation such as [OpenMPI](https://www.open-mpi.org/) or [MPICH](https://www.mpich.org/)

- [Boost C++ Libraries](http://www.boost.org/) Please be sure that the
  boost library is compiled with the same C++ compiler you are using.
  Building with CMake requires Boost 1.70 or later.

- [The GNU Multiprecision Library](https://gmplib.org/) (6.2.1 or later).  Be sure to
  enable C++ support by configuring with the option `--enable-cxx`.

- [The GNU MPFR Library](https://www.mpfr.org/)  (4.1.0 or later)

- [libxml2](http://www.xmlsoft.org/).  Only the C library is required.

- [RapidJSON](http://rapidjson.org/)

- A BLAS library such as [OpenBLAS](http://www.openblas.net/)

- [Python](https://python.org) (2.7 or later), if you build SDPB with waf.

- [CMake](https://cmake.org/) (3.21 or later)

- [libarchive](https://github.com/libarchive/libarchive)

- [FLINT](https://github.com/flintlib/flint) (2.8.0 or later)

- [MPSolve](https://github.com/robol/MPSolve) (3.2.2 or later)

- [Elemental (fork)](https://gitlab.com/bootstrapcollaboration/elemental) (a version with exact +-1 scalings, `EL_EXACT_UNIT_SCALING`; the build stops with an error on older versions)

SDPB has been tested on Linux and macOS.

If you are using [Homebrew](https://brew.sh) package manager, follow installation instructions for [macOS](docs/site_installs/Apple_MacBook.md).

# Installation

1. Download the fork of [Elemental](https://gitlab.com/bootstrapcollaboration/elemental)

        git clone https://gitlab.com/bootstrapcollaboration/elemental.git

2. Make the build directory and cd into it.

        mkdir -p elemental/build
        cd elemental/build

3. Configure Elemental.  This can be rather tricky.  You may have to specify where the Boost, GMP, and BLAS libraries are.  If you are using [modules](http://modules.sourceforge.net/), you may have to load modules.  If these define appropriate environment variables, then the configure should be relatively easy.  For example, on Yale's Grace cluster, commands that work are
   
        module load git CMake GCCcore/6.4.0 OpenMPI/2.1.2-GCC-6.4.0-2.28 Boost/1.66.0-foss-2018a OpenBLAS/0.2.20-GCC-6.4.0-2.28 GMP/6.1.2-GCCcore-6.4.0 MPFR/4.0.1-GCCcore-6.4.0 Python/3.6.4-foss-2018a
        export CXX=mpicxx
        export CC=mpicc
        cmake .. -DCMAKE_INSTALL_PREFIX=$HOME/project/install

    On Harvard's Odyssey3 cluster, the default Boost module does not
    work with the most up-to-date compiler.
    
        module load gcc/9.2.0-fasrc01 cmake/3.16.1-fasrc01 OpenBLAS/0.3.7-fasrc02 openmpi/4.0.2-fasrc01 eigen/3.3.7-fasrc02 libxml2/2.7.8-fasrc02 metis/5.1.0-fasrc01
        module unload boost
        export CXX=mpicxx
        export CC=mpicc
        cmake .. -DCMAKE_INSTALL_PREFIX=$HOME/install

    On a Debian Buster laptop, use sudo or the root account to
    install these packages
    
        apt-get install openmpi-bin libopenmpi-dev libgmp-dev libmpfr-dev libmpfrc++-dev libboost-all-dev g++ cmake libopenblas-dev libxml2-dev git libmetis-dev pkg-config rapidjson-dev
    
    and then configure as a normal user
    
        cmake .. -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_C_COMPILER=mpicc -DCMAKE_INSTALL_PREFIX=/home/boo/qft/src/elemental/install

4. Build and install Elemental

        make && make install
        cd ../..

5. Install [FLINT](https://github.com/flintlib/flint) library
 
        git clone https://github.com/flintlib/flint.git
        cd flint
        ./bootstrap.sh
        ./configure --disable-static --prefix=$HOME/install
        make
        make check
        make install
        cd ..

   If you have GMP 6.2.0 or earlier, you should use FLINT 3.0.1 or earlier (`git checkout v3.0.1`) and run `configure` with `--disable-gmp-internals` flag to prevent `mpn_gcd_11 not found` error.
   
   See [FLINT documentation](https://flintlib.org/doc/building.html) for installation instructions.

6. Install [MPSolve](https://github.com/robol/MPSolve) 

        git clone https://github.com/robol/MPSolve.git
        cd MPSolve
        ./autogen.sh
        CC=mpicc CXX=mpicxx ./configure --prefix=$HOME/install --disable-dependency-tracking --disable-examples --disable-ui --disable-graphical-debugger --disable-documentation
        make && make install
        cd ..

7. Download SDPB

        git clone https://github.com/davidsd/sdpb
        cd sdpb

    You must use git.  The tarball generated by github will not work with waf.
    With CMake, you can build from a tarball if you set the version manually, see [Building with CMake](#building-with-cmake).

8. Configure the project using the included version of [waf](https://waf.io).
   You can also use CMake instead of waf for steps 8 and 9, see [Building with CMake](#building-with-cmake). Waf can usually find libraries that are in
   system directories or have corresponding environment variables. You may have to explicitly tell it where other
   libraries are. If you are having problems, running `./waf --help` will give you a list of options.
   
   For example, on Debian buster, a working command is

        CC=mpicc CXX=mpicxx ./waf configure --elemental-dir=$HOME/install --flint-dir=$HOME/install --mpsolve-dir=$HOME/install

9. Type `./waf` to build the executable in `build/sdpb`. This will create eight executables in the `build/` directory:

    * `sdpb`: Semidefinite program solver
       * `pmp2sdp`: Convert Polynomial Matrix Program (PMP) in JSON, Mathematica or XML format to `sdpb` input.
    * `outer_limits`: Semidefinite program solver using the outer approximation (experimental)
       * `pmp2functions`: Convert PMP in JSON, Mathematica or XML format to `outer_limits` input.
    * `spectrum`: Extract the spectrum given the solution and `sdp/pmp_info.json` generated by pmp2sdp.
    * `approx_objective`: Compute an approximate objective given a solution to a nearby SDP.
    * `unit_tests`: Unit tests.
    * `integration_tests`: End-to-end tests for `sdpb` and other executables. The tests use data from `test/data/` folder.

Running

        ./build/sdpb --help

should give you a usage message. HPC systems may require you to run
all jobs through a batch system. You will need to consult the
documentation for your individual system.

# Building with CMake<a name="building-with-cmake" />

Instead of waf (steps 8 and 9 above), you can build SDPB with CMake 3.21 or later:

        cmake -B build -DCMAKE_PREFIX_PATH=$HOME/install
        cmake --build build -j 8
        cmake --install build --prefix $HOME/install/sdpb

The executables are created in the `build/` directory, the same as with waf.
The last command is optional, it copies the executables (without tests) to `$HOME/install/sdpb/bin`.

CMake finds packages in system directories and in `CMAKE_PREFIX_PATH`,
a list of installation prefixes separated by `;`, e.g. `-DCMAKE_PREFIX_PATH="$HOME/install;/opt/openblas"`.
For a single package, you can set `<Package>_ROOT` instead, e.g. `-DFLINT_ROOT=$HOME/flint`.
Package names are `Boost`, `GMP`, `MPFR`, `Elemental`, `LibXml2`, `RapidJSON`, `LibArchive`, `FLINT`, `CBLAS`
and `MPSolve`.
The configure output shows the version and location of each package found.

| waf                                                            | CMake                                                                     |
|----------------------------------------------------------------|---------------------------------------------------------------------------|
| `./waf configure --elemental-dir=DIR --flint-dir=DIR2 ...`     | `cmake -B build -DCMAKE_PREFIX_PATH="DIR;DIR2"`                           |
| `--boost-dir=DIR` (or any other `--<package>-dir`)             | `-DBoost_ROOT=DIR`                                                        |
| `--cblas-libs=...`, `--cblas-libdir=...`                       | `-DCBLAS_LIBRARY=/full/path/to/libblas.so` (OpenBLAS by default)          |
| `--prefix=DIR`, then `./waf install`                           | `cmake --install build --prefix DIR`                                      |
| `CXX=mpicxx ./waf configure`                                   | Not needed: CMake finds MPI itself. To choose a compiler, set `CXX` before the first `cmake` call. |
| `CXXFLAGS=... ./waf configure`                                 | `-DCMAKE_CXX_FLAGS=...`                                                   |
| `./waf`                                                        | `cmake --build build -j 8`                                                |
| `mpirun -n 6 ./build/unit_tests` and `./build/integration_tests` | `ctest --test-dir build --output-on-failure`                            |

Notes:

- CMake remembers the packages it found in `build/CMakeCache.txt`. If you change `CMAKE_PREFIX_PATH`
  or install a package to a new place, remove the `build/` directory and run `cmake -B build ...` again.
- IDEs run CMake without your command-line options. In CLion, add e.g. `-DCMAKE_PREFIX_PATH=/home/user/install`
  to `CMake options` in `Settings | Build, Execution, Deployment | CMake`.
  Alternatively, set the `CMAKE_PREFIX_PATH` environment variable, e.g. `export CMAKE_PREFIX_PATH=$HOME/install`
  in `~/.profile`.
- CMake also searches installation prefixes of the directories in your `PATH`.
  For example, if Conda or Homebrew is in your `PATH`, CMake may find its Boost instead of the system one.
  Check the configure output, and set e.g. `-DBoost_ROOT=/usr` if needed.
- Messages like `Could NOT find boost_stacktrace_backtrace` are harmless: these Boost libraries are optional.
- If headers of one package are installed next to another package (e.g. old FLINT headers in the Elemental
  installation directory), the build may use the wrong headers or libraries. CMake checks for this and stops with an error
  listing the conflicting files. Install the packages to separate directories.
- The build directory cannot be shared between waf and CMake. Remove the waf `build/` directory
  or use another one, e.g. `cmake -B cmake-build`.
- The default build type is `Release` (`-O3 -g`, the same as waf). For debugging, use `-DCMAKE_BUILD_TYPE=Debug`.
- The version printed by `sdpb` comes from `git describe` and is updated at every build.
  To set it manually, e.g. when building without git, use `-DSDPB_VERSION_STRING=3.1.0`.

# Tests<a name="tests" />

You can check the installation by running `unit_tests` and `integration_tests` (takes up to several minutes):

        mpirun -n 6 ./build/unit_tests
        ./build/integration_tests

If some integration test case fails, you may check the test logs in `test/out/log/` and files generated during
the test run in `test/out/`, both in the build directory, e.g. `build/test/out/log/`.

By default, `integration_tests` uses `mpirun` command to run `sdpb` and other executables. You can also provide a custom
command for your HPC, e.g.:

        ./build/integration_tests --mpirun="srun --mpi=pmi2" 

For more command-line options,
see [Catch2 documentation](https://github.com/catchorg/Catch2/blob/devel/docs/command-line.md).

You can also run both unit and integration tests via the script

        ./test/run_all_tests.sh

It also supports custom mpirun command, e.g.

        ./test/run_all_tests.sh srun --mpi=pmi2

The script runs the tests from `build/`. For another build directory, use e.g.

        ./test/run_all_tests.sh --build-dir=cmake-build srun --mpi=pmi2

If you built SDPB with CMake, you can also run both tests with `ctest`.
To use a custom mpirun command, set it when configuring:

        cmake -B build -DSDPB_TEST_MPIRUN="srun --mpi=pmi2"
        ctest --test-dir build --output-on-failure

# Getting Help<a name="getting-help" />
If you are having problems with installation, you can [create an issue on GitHub](https://github.com/davidsd/sdpb/issues/new).
Be sure to include what system you are trying
to install SDPB on, what you typed, and the **FULL** error message
(even if you think it is too long).

If installation was successful but some test case fails, please include also the console output and (in the case of
integration tests) the corresponding logs, e.g. `build/test/out/log/sdpb/run.stdout.log`
and `build/test/out/log/sdpb/run.stderr.log`.

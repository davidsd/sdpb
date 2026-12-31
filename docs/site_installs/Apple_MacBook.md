# Apple MacBook

These instructions have been tested for MacBook Air M1, MacBook Air M2 and MacBook Air 2017 (Intel i5).

The only difference is that for ARM processors you have to set `-arch arm64` compiler flag for sdpb (see below).

# Build SDPB from sources

## Homebrew packages

If you don't have Homebrew package manager, install it following official instructions from https://brew.sh/. Add brew
to path following instructions shown after installing.

Then you can install packages required for SDPB:

    brew install gmp mpfr boost rapidjson libarchive openblas flint cmake open-mpi tbb metis automake libtool pkgconf bison

You can see installation directory and another information for a package (e.g. `boost`)
by calling `brew info <package>` (e.g. `brew info boost`).

## Python

On some laptops, waf fails with `bunzip2: Data integrity error when decompressing` when
using default Python 3.

In that case, you should install Python 2 using macOS installer from https://www.python.org/downloads/release/python-2718/

On other laptops, Python 2 fails instead, so that one has to call `python3 ./waf` instead of `./waf` for all waf commands (`waf configure`, `waf`, `waf install`).

## Elemental

    git clone https://gitlab.com/bootstrapcollaboration/elemental.git
    cd elemental
    mkdir build
    cd build
    cmake .. -DCMAKE_INSTALL_PREFIX=$HOME/install -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_C_COMPILER=mpicc
    make && make install
    cd ../..

## MPSolve

    git clone https://github.com/robol/MPSolve.git
    cd MPSolve
    ./autogen.sh
    CC=mpicc CXX=mpicxx LDFLAGS="-L$(brew --prefix gmp)/lib" CPPFLAGS="-I$(brew --prefix gmp)/include" YACC=$(brew --prefix bison)/bin/yacc ./configure --prefix=$HOME/install --disable-dependency-tracking --disable-examples --disable-ui --disable-graphical-debugger --disable-documentation
    make && make install
    cd ..

## sdpb

### Checkout
    git clone https://github.com/davidsd/sdpb.git
    cd sdpb 

### Configure

    CXXFLAGS="${CXXFLAGS} -D_GNU_SOURCE=1" ./waf configure --elemental-dir=$HOME/install --mpsolve-dir=$HOME/install --boost-dir=$(brew --prefix boost) --gmpxx-dir=$(brew --prefix gmp) --mpfr-dir=$(brew --prefix mpfr) --rapidjson-dir=$(brew --prefix rapidjson) --libarchive-dir=$(brew --prefix libarchive) --flint-dir=$(brew --prefix flint) --cblas-dir=$(brew --prefix openblas) --tbb-dir=$(brew --prefix tbb) --prefix=$HOME/install/sdpb/master

If waf fails to find some package, e.g. `boost`, check the installation directory by calling, e.g. `brew info boost` and
update `--boost-dir` argument above.

The above `./waf configure` command works or x86 processors (e.g. Intel i5), but may fail for or ARM processors (e.g.
M2) with linker warnings `found architecture 'arm64', required architecture 'x86_64` in `build/config.log`.
In that case, you should set `-arch arm64` flag explicitly:

    CXXFLAGS="${CXXFLAGS} -D_GNU_SOURCE=1 -arch arm64" LDFLAGS="${LDFLAGS} -arch arm64" ./waf configure --elemental-dir=$HOME/install --mpsolve-dir=$HOME/install --boost-dir=$(brew --prefix boost) --gmpxx-dir=$(brew --prefix gmp) --mpfr-dir=$(brew --prefix mpfr) --rapidjson-dir=$(brew --prefix rapidjson) --libarchive-dir=$(brew --prefix libarchive) --flint-dir=$(brew --prefix flint) --cblas-dir=$(brew --prefix openblas) --tbb-dir=$(brew --prefix tbb) --prefix=$HOME/install/sdpb/master

### Compile and install

    ./waf                   # build binaries
    ./build/sdpb --help     # run SDPB binary
    ./test/run_all_tests.sh # run tests to check correctness
    ./waf install           # install sdpb to --prefix=$HOME/install/sdpb/master

### Build with CMake

Instead of waf, you can use CMake (see also [Building with CMake](../../Install.md#building-with-cmake)):

    cmake -B build -DCMAKE_PREFIX_PATH="$HOME/install;$(brew --prefix);$(brew --prefix openblas);$(brew --prefix libarchive)"
    cmake --build build -j 8                         # build binaries
    ./test/run_all_tests.sh                          # run tests to check correctness
    cmake --install build --prefix $HOME/install/sdpb/master

Homebrew does not link `openblas` and `libarchive` to `$(brew --prefix)`, so their prefixes are listed separately.
CMake sets `-D_GNU_SOURCE` itself. If linking fails with `found architecture 'arm64', required architecture 'x86_64'`,
add `-DCMAKE_OSX_ARCHITECTURES=arm64` to the first command.

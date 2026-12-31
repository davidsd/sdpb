# syntax=docker/dockerfile:1

# This file contains three stages: 'build', 'install', 'test'
# https://docs.docker.com/develop/develop-images/dockerfile_best-practices/#use-multi-stage-builds
#
# 'build' builds sdpb binaries. This image is heavy, because it contains all sources etc.
# 'install' contains only sdpb binaries (in /usr/local/bin/) + necessary dynamic libraries
# 'test' is based on 'install', but also copies sdpb/build/, sdpb/test/ and sdpb/docs/json_schema/ folders to /home/testuser/sdpb/
# - this allows to in order to run unit and integration tests by calling sdpb/test/run_all_tests.sh
# Final (lightweight) image is made from 'install' target.
#
# How to check that SDPB image works:
#
# docker build . -t sdpb
# docker run sdpb mpirun --allow-run-as-root sdpb --help
#
# How to run unit/integration tests to check that SDPB works correctly:
#
# docker build . -t sdpb-test --target test
# docker run sdpb-test ./test/run_all_tests.sh mpirun --oversubscribe
#
# Note: 'mpirun --oversubscribe' is necessary only if your environment has less than 6 CPUs available

# Elemental binaries built from https://gitlab.com/bootstrapcollaboration/elemental.git
# based on the same alpine:3.24 build as below

# Built from https://github.com/vasdommes/flint/tree/docker-main
FROM vasdommes/flint:main AS flint

FROM bootstrapcollaboration/elemental:master AS build

RUN apk add \
    autoconf \
    automake \
    binutils \
    byacc \
    cmake \
    flex \
    g++ \
    git \
    make \
    python3 \
    unzip  \
    boost-dev \
    gmp-dev \
    libarchive-dev \
    libtool \
    libxml2-dev \
    mpfr-dev \
    onetbb-dev \
    openblas-dev \
    openmpi \
    openmpi-dev \
    pkgconf \
    rapidjson-dev
# Include FLINT
COPY --from=flint /usr/local /usr/local
COPY --from=flint /usr/local/lib /usr/local/lib
COPY --from=flint /usr/local/include /usr/local/include

WORKDIR /usr/local/src
# Build MPSolve (takes ~1 minute)
# TODO: create separate MPSolve image?
# A fixed commit, since the image must name the exact source (MPSolve is under the GPL).
# No tag has the functions that SDPB needs (3.2.2 or later).
ARG MPSOLVE_COMMIT=cb740e74def00ba5463a8339b5e8874b5d046e22
RUN git init --quiet MPSolve && \
    cd MPSolve && \
    git fetch --depth=1 https://github.com/robol/MPSolve.git "$MPSOLVE_COMMIT" && \
    git checkout --quiet FETCH_HEAD && \
    ./autogen.sh && \
    CC=mpicc CXX=mpicxx \
        ./configure --disable-dependency-tracking --disable-examples --disable-ui --disable-graphical-debugger --disable-documentation && \
    make && \
    make check && \
    make install && \
    echo "simple mpsolve test:" && \
    mpsolve -p "x^4 - 6*x^9 + 6/7*x + 5"

# License files for the final image. Those of FLINT, Elemental and METIS come from the images above.
WORKDIR /usr/local/share/licenses
# RapidJSON is header-only: its code is compiled into the programs
ADD https://raw.githubusercontent.com/Tencent/rapidjson/v1.1.0/license.txt rapidjson/
# ls: stop if the FLINT or Elemental image doesn't have its license files
# chmod: files from ADD are readable only by root
RUN ls flint/SOURCE elemental/SOURCE metis/SOURCE && \
    mkdir mpsolve && \
    cp ../../src/MPSolve/COPYING mpsolve/ && \
    printf '%s\n' \
        "Sources of SDPB and of the libraries built for this image, and of RapidJSON (header-only)." \
        "SDPB (MIT): https://github.com/davidsd/sdpb, for the version see 'sdpb --version'" \
        "MPSolve (GPL 3 or later): https://github.com/robol/MPSolve/tree/$MPSOLVE_COMMIT" \
        "    built with the commands in the Dockerfile of SDPB, https://github.com/davidsd/sdpb" \
        "FLINT (LGPL 3 or later): see flint/SOURCE" \
        "Elemental (BSD 2-clause, with SuiteSparse, LGPL 2.1 or later): see elemental/SOURCE" \
        "METIS (Apache 2.0, with code from the GNU C Library, LGPL 2.1 or later): see metis/SOURCE" \
        "RapidJSON (MIT): https://github.com/Tencent/rapidjson/tree/v1.1.0, with the patches of Alpine Linux" \
        "The other libraries are packages of Alpine Linux, https://pkgs.alpinelinux.org" \
        > SOURCES && \
    chmod -R a+rX .

WORKDIR /usr/local/src/sdpb
# Build SDPB from current sources, print build/config.log if waf configuration failed
COPY . .
# Build system: waf (default) or cmake, e.g. docker build . --build-arg BUILD_SYSTEM=cmake
# Declared after all dependencies, so that waf and CMake builds share their layers.
ARG BUILD_SYSTEM=waf
# Both also check that a program builds with the installed libsdpb (CMake package or pkg-config),
# after checking the lists of installed headers.
# The image only runs the programs: libsdpb (static) and its package files are removed after the test.
RUN python3 dev/check_installed_headers.py && \
    if [ "$BUILD_SYSTEM" = cmake ]; then \
        cmake -B build && \
        cmake --build build -j "$(nproc)" && \
        cmake --install build && \
        OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
            ctest --test-dir build -R cmake_package --output-on-failure; \
    elif [ "$BUILD_SYSTEM" = waf ]; then \
        (./waf configure --elemental-dir=/usr/local --flint-dir=/usr/local --prefix=/usr/local \
            || (cat build/config.log && exit 1) \
        ) && \
        python3 ./waf && \
        python3 ./waf install && \
        OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
            ./test/consumer/test_pkg_config.sh /usr/local /tmp/sdpb-consumer && \
        rm -rf /tmp/sdpb-consumer; \
    else \
        echo "Unknown BUILD_SYSTEM=$BUILD_SYSTEM, expected waf or cmake" && exit 1; \
    fi && \
    rm -rf /usr/local/lib/libsdpb.a /usr/local/lib/pkgconfig/sdpb.pc /usr/local/lib/cmake/SDPB

# Take only sdpb binaries + load necessary dynamic libraries
# libboost_stacktrace_addr2line is not packaged separately, only in boost1.84-libs (all Boost libraries).
# binutils provides addr2line, which prints function names and source locations in stacktraces.
FROM alpine:3.24 AS install
RUN apk add \
    binutils \
    boost1.84-libs \
    gmp \
    libarchive \
    libgmpxx \
    libstdc++ \
    libxml2 \
    mpfr \
    onetbb \
    openblas \
    openmpi \
    openssh
COPY --from=build /usr/local/bin /usr/local/bin
COPY --from=build /usr/local/lib /usr/local/lib
COPY --from=build /usr/local/share/licenses /usr/local/share/licenses
COPY LICENSE /usr/local/share/licenses/sdpb/

# Separate test target, see
# https://docs.docker.com/language/java/run-tests/#multi-stage-dockerfile-for-testing
# Contains /home/testuser/sdpb/build, /home/testuser/sdpb/test and /home/testuser/sdpb/docs/json_schema folders,
# which is sufficient to run tests as shown below:
#
# docker build . -t sdpb-test --target test
# docker run sdpb-test ./test/run_all_tests.sh mpirun --oversubscribe
FROM install AS test
# For test/known_answers
RUN apk add python3
# Create testuser to run Docker non-root (and avoid 'mpirun --allow-run-as-root' warning)
RUN addgroup --gid 10000 testgroup && \
    adduser --disabled-password --uid 10000 --ingroup testgroup --shell /bin/sh testuser
WORKDIR /home/testuser/sdpb
# Tests write to build/test/out
COPY --from=build --chown=testuser:testgroup /usr/local/src/sdpb/build build
COPY --from=build --chown=testuser:testgroup /usr/local/src/sdpb/test test
# unit_tests checks the schemas
COPY --from=build --chown=testuser:testgroup /usr/local/src/sdpb/docs/json_schema docs/json_schema
COPY --from=build --chown=testuser:testgroup /usr/local/src/sdpb/docs/Library.md docs/Library.md
# For each stack frame of an exception, Boost.Stacktrace starts addr2line, which reads all debug info of the program.
# On CI, this took 20 s per exception in unit_tests on 6 ranks. Without addr2line, the stacktrace has only addresses;
# the message still has the function, file and line that throw.
RUN rm /usr/bin/addr2line
USER testuser:testgroup

# Resulting image
FROM install
# TODO best practices suggest to run containter as non-root.
# https://github.com/dnaprawa/dockerfile-best-practices#run-as-a-non-root-user
# But this requires some extra work with permissions when mounting folders for docker run.
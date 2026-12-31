# Experimental SDPB branches

Check out one branch in a fresh SDPB clone. Neither has had a human review yet,
so compare it with `master` on a problem whose answer you know before relying on it.

- **CPU** · [`experimental-cpu`](https://github.com/davidsd/sdpb/tree/experimental-cpu)
  has a multithreaded solver and an updated `pmp2sdp`. Follow [Install.md](https://github.com/davidsd/sdpb/blob/experimental-cpu/Install.md#building-with-cmake)
  for the CMake build with oneTBB.
- **NVIDIA GPU** · [`gpu-sdpa`](https://github.com/davidsd/sdpb/tree/gpu-sdpa)
  runs `sdpb` on one or more H100 or H200 cards. Follow [Install.md](https://github.com/davidsd/sdpb/blob/gpu-sdpa/Install.md#building-with-cmake)
  with CUDA 12.2 or later, add `-DSDPB_ENABLE_GPU=ON` when configuring CMake
  and pass [`--gpu`](https://github.com/davidsd/sdpb/blob/gpu-sdpa/src/gpu/README.md#sdpb---gpu) to `sdpb`.
  The rest of this page is about the CPU branch.

## Running the CPU branch

Put this build’s executables first on your `PATH`. Run `sdpb` directly on a workstation.
On a cluster, start one MPI process per socket with all its cores available to the
threads. Multiple processes need at least two cores each.

`--maxMemory` defaults to 70% of available memory per node at startup, accounting
for the job limit. It limits memory kept for reuse. Active matrices can exceed it.
Use fresh output and checkpoint directories when switching from `master`.
Its binary checkpoints are incompatible.

**Adaptive digits.** By default (`--searchDirectionPrecision=reduced`), `sdpb`
starts at full precision. Later steps use the previous step’s accuracy to choose
the precision of the search direction, retrying at full precision if necessary.
The iterate and stopping tests keep the requested precision.
**To disable adaptation**, add `--searchDirectionPrecision=full` to `sdpb`.

**Ordinary warm start.** Solve A, then use its checkpoint to start a nearby
problem B. We recommend `--encodingPoints poleQuadrature` in both conversions.
It chooses sample points using the poles of each block’s reduced prefactor.
In our tests this mattered most for the precision: a scalar bound that needed
384 bits with the default points, `samplePoints`, needed 128. Both programs
stay in the original basis.

```sh
pmp2sdp -i A.json -o A --precision 512 --encodingPoints poleQuadrature
sdpb -s A --precision 256
pmp2sdp -i B.json -o B --precision 512 --encodingPoints poleQuadrature
sdpb -s B --precision 256 -i A.ck
```

**Framing a cold start.** For a cold solve of a larger mixed system, try
*framing* as well: `pmp2sdp` changes the basis of the functional so
that the first linear system is well conditioned. On an O(2) system with 3,048
components it cut 66 steps to 41, and 42 to 29 at a second point, and saved
14–23% of the time with the longer conversion included. On the scalar bound it
saved nothing.

```sh
pmp2sdp -i A.json -o A --precision 512 --encodingPoints poleQuadrature --workingBasisPrecision 384
sdpb -s A --precision 256
pmp2sdp -i B.json -o B --precision 512 --encodingPoints poleQuadrature
sdpb -s B --precision 256 -i A.ck/home
```

Run this example in a fresh directory. The converter computes the basis at
384 bits and writes a 512-bit SDP. Solve within the SDP precision and the
default build’s limit of 1,728 bits. A successful framed solve saves a copy
in the original basis in `A.ck/home`. Use that copy for B without framing.
To resume an interrupted solve of A, repeat its own `sdpb` command.

**For either warm start**, keep the sample points and sampling rule the same
in A and B. Coefficients may change. Keep the same functional components and
the same one eliminated by normalization. Keep the blocks in order with
matching labels, dimensions and domains. Check unlabeled blocks yourself.
See [Checkpoints](https://github.com/davidsd/sdpb/blob/experimental-cpu/docs/Usage.md#checkpoints).

## Credit

Use of each branch requires crediting its contributors, citing SDPB as in
[Attribution](https://github.com/davidsd/sdpb/blob/master/Readme.md#attribution)
and naming the branch you used.

- **CPU** · David Simmons-Duffin, Vasiliy Dommes and Zechuan Zheng.
- **GPU** · David Simmons-Duffin, Vasiliy Dommes, Antoine Tilloy and Zechuan Zheng.

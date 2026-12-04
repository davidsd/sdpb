# sdp_points

The encoding points of an SDP at a state, and the state carried into them: what a walk does once at its first state,
so that every SDP of the walk is written at points that fit its dual iterate.

    sdp_points --state <checkpoint or text state> --sdp <default-encoding SDP> --out <dir> [--jobs N] [--python PY] -- <launcher ...>

Writes `<dir>/points.json` (for `pmp2sdp --encodingPoints file --encodingPointsFile`, and `sdp_reencode --encodingPointsFile`)
and `<dir>/S0`, the state at those points (`sdpb --initialCheckpointDir`). The steps, their order and each one's options are in
the script's header. It runs `sdpb`, `sdp_reencode` and `pmp2sdp` from its own folder (SDPB's build or bin folder; both waf and
CMake put it there).

`sdp_points_detadj.py` is the rule (det-adj), in Python with python-flint's ball arithmetic.
Its Python needs `requirements.txt`. It takes 161–176 s once per walk on a large Ising problem (120 blocks in parallel), so it stays in Python.

Test: `ctest -R sdp_points` (`test/sdp_points_test.sh`; set `-DSDPB_TEST_PYTHON=<python with python-flint>`, skipped
otherwise): on the Ising+T nmax 3 toy (`test/data/sdp_points`, blocks of size 1–4), points byte-identical to those of the four
steps it replaces, the carried state loads, and a state 8 iterations later gives other points.

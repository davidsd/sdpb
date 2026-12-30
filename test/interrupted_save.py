"""Stop one SDPB process at each stage of a save, then repeat its command."""
import json
import os
import signal
import subprocess
import sys
import tempfile
from decimal import Decimal, localcontext
from pathlib import Path

import ope_oracle

REQUEST = "HigherPrecisionNeeded"
OPTIMUM = "PrimalDualOptimal"


def solve(build, sdp, root, bits, cut=None, *, text=False, repair=False):
    ck = root / "ck"
    out = root / "out"
    command = [build / "sdpb", "-s", sdp, "-o", out, "-c", ck, f"--precision={bits}",
               "--dualityGapThreshold=1e-50", "--primalErrorThreshold=1e-50", "--dualErrorThreshold=1e-50"]
    if text:
        command.extend(["-i", ck / "higher_precision/iterate", "--noFinalCheckpoint"])
    if repair:
        command[command.index("-c") + 1] = root / "fresh"
        command.extend(["-i", ck])
    env = os.environ.copy()
    if cut:
        env.update(LD_PRELOAD=str(sdp.parent / "interrupt.so"), INTERRUPT_SAVE=str(ck / cut))
    run = subprocess.run(command, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
    if cut:
        assert run.returncode == -signal.SIGKILL, (cut, run.returncode, run.stdout)
        assert (ck / cut).exists(), cut
        return
    if run.returncode:
        raise RuntimeError(run.stdout)
    report = json.loads((out / "out.json").read_text())
    reason = report["terminateReason"]
    if reason == OPTIMUM:
        # det M at the lower bound v = -2 is 103/16 - 19u - 19u^2.
        with localcontext() as context:
            context.prec = 80
            optimum = (1 + (Decimal(179) / 76).sqrt()) / 2
            for key in ("primalObjective", "dualObjective"):
                assert abs(Decimal(report[key]) - optimum) < Decimal("1e-45"), report
    return reason


def exercise(build, sdp, root, bits, cut):
    root.mkdir()
    text = cut == "higher_precision/iterate.old"
    if bits == 256 or text:
        assert solve(build, sdp, root, 160) == REQUEST
    solve(build, sdp, root, bits, cut, text=text)
    try:
        reason = solve(build, sdp, root, bits, text=text)
    except RuntimeError as error:
        # A second request needs the occupied staging directory again.
        # A second export likewise needs home.new. Keep both for inspection.
        expected = {"higher_precision/iterate.new/y.txt": "Cannot stage the retry",
                    "higher_precision/request.json.tmp": "Cannot stage the retry",
                    "home.new/checkpoint_1_0": "Move aside"}
        if cut not in expected or expected[cut] not in str(error):
            raise
        print("Occupied staging directory", cut, flush=True)
        reason = solve(build, sdp, root, 256, repair=True)
    if reason == REQUEST and bits == 160:
        reason = solve(build, sdp, root, 256, text=text)
    assert reason == OPTIMUM, reason


def setup(build, folder):
    subprocess.run(["cc", "-shared", "-fPIC", "-o", folder / "interrupt.so",
                    Path(__file__).with_name("interrupt_save.c"), "-ldl"], check=True)
    inputs = [json.loads((ope_oracle.DATA / name).read_text()) for name in ("matrix.json", "bounds.json")]
    return ope_oracle.Tests(build, [], folder, ope_oracle.WORKING_BASIS).convert("working", *inputs)


CASES = [(160, "higher_precision/iterate.new/y.txt"), (160, "higher_precision/request.json.tmp"),
         (160, "higher_precision/iterate"), (160, "higher_precision/request.json"),
         (256, "checkpoint_2_0"), (256, "checkpoint_new.json"), (256, "checkpoint.json"),
         (256, "home.new/checkpoint_1_0"), (160, "higher_precision/iterate.old")]


def main(build):
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        sdp = setup(build, folder)
        for i, (bits, cut) in enumerate(CASES):
            exercise(build, sdp, folder / str(i), bits, cut)
            print("Restarted after", cut, flush=True)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run the tests with assertions enabled")
    main(Path(sys.argv[1]).resolve())

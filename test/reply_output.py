"""Linux, Open MPI. Run python3 test/reply_output.py BUILD PROCESSES with 1 and 2 processes."""
import json
import os
import select
import signal
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import ope_oracle as oracle


def disconnect(tests, sdp):
    # Bypass mpirun's forwarding. Close only the reply pipe, leaving stdin
    # open and the log in a file, while the oracle waits for a request.
    pipe = tests.folder / "replies"
    os.mkfifo(pipe)
    # Hold the input FIFO open in each process. A launcher closing stdin
    # could otherwise let the oracle exit normally before the disconnect.
    os.mkfifo(str(pipe) + ".in")
    launch = [*tests.launcher, "sh", "-c", 'exec "$@" <> "$0.in" > "$0"', pipe]
    command = tests.command("ope_oracle", sdp, "--opeMatrix=ope", *oracle.JUMPS, launcher=launch)
    with os.fdopen(os.open(pipe, os.O_RDWR), "rb") as reader, subprocess.Popen(
            command, stdin=subprocess.DEVNULL) as process:
        try:
            assert select.select([reader], [], [], 60)[0], tests.log.read_text()
            assert json.loads(reader.readline()) == {"opeMatrix": "ope", "size": 2}
            reader.close()
            assert process.wait(timeout=30) == signal.SIGTERM, (process.returncode, tests.log.read_text())
        finally:
            if process.poll() is None:
                process.kill()


def check(build, processes, folder):
    library = folder / "messages.so"
    subprocess.run(["mpicc", "-Wall", "-Wextra", "-shared", "-fPIC", Path(__file__).with_name("library_messages.c"),
                    "-o", library], check=True)
    launcher = ["mpirun", "--bind-to", "none", "-np", str(processes)]
    tests = oracle.Tests(build, launcher, folder, [])
    sdp = tests.convert("program", oracle.feasibility_program(
        [[-1, 0], [0, -1]], [[3, Fraction(1, 4)], [Fraction(1, 4), -4]]))
    disconnect(tests, sdp)
    print(processes, "processes: disconnected reader detected", flush=True)

    noisy = [*launcher, "env", f"LD_PRELOAD={library}"]
    command = tests.command("ope_oracle", sdp, "--opeMatrix=ope", *oracle.JUMPS, launcher=noisy)
    requests = oracle.request([1, 0]) + oracle.request([1, 2])
    output = subprocess.run(command, input=requests, text=True, stdout=subprocess.PIPE, check=True, timeout=60).stdout
    log = tests.log.read_text()
    assert "library " not in output and output.endswith("\n"), output
    replies = list(map(json.loads, output.splitlines()))
    assert log.count("library starting MPI") == processes, log
    assert log.count("library handling request") == 2 * processes, log
    header, excluded, allowed = replies
    assert header == {"opeMatrix": "ope", "size": 2}, header
    oracle.check_reply(excluded, 1, [1, 0], None, oracle.EXCLUDED, "cold")
    oracle.check_reply(allowed, 2, [1, 2], None, oracle.ALLOWED, "warm_start")

    def run(program, *args):
        # The launcher itself can mix the two streams, so log inside each process.
        log = folder / "messages.log"
        log.write_text("")
        command = [*noisy, "sh", "-c", 'exec "$@" 2>> "$0"', log, build / program, *args]
        result = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE, timeout=60)
        assert log.read_text().count("library starting MPI") == processes, log.read_text()
        return result.stdout

    assert "--opeMatrix" in run("ope_oracle", "--help")
    assert "Dependencies:" in run("ope_oracle", "--version")
    assert "--newSdp" in run("approx_objective", "--help")
    bounds = tests.convert("bounds", json.loads((oracle.DATA / "bounds.json").read_text()))
    tests.solve(bounds, "--writeSolution=x,y,X,Y", "--dualityGapThreshold=1e-30")
    result, = json.loads(run("approx_objective", "--precision=512", "--sdp", bounds,
                             "--newSdp", bounds, "--solutionDir", tests.out))
    assert oracle.close(Fraction(result["objective"]), 3, "1e-25"), result
    for key in ("d_objective", "dd_objective"):
        assert abs(Fraction(result[key])) < Fraction("1e-25"), result
    print(processes, "processes: library messages in log, replies, estimates and command-line text passed")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(), int(sys.argv[2]), Path(tmp))

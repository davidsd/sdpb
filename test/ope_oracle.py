#!/usr/bin/env python3
"""ope_oracle: the answers against ordinary solves and known ones, and everything that can go wrong with the requests

    python3 test/ope_oracle.py [--quick] <build directory> [<launcher>...]

e.g. with the launcher mpirun --bind-to none -n 2. Only sdpb and ope_oracle use it.
"""
import contextlib
import json
import random
import select
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data/ope_oracle"
JUMPS = ["--detectPrimalFeasibleJump", "--detectDualFeasibleJump", "--primalErrorThreshold=1e-200",
         "--dualErrorThreshold=1e-200"]
EXCLUDED, ALLOWED = "DualFeasibleJumpDetected", "PrimalFeasibleJumpDetected"
WORKING_BASIS = ["--encodingPoints", "poleQuadrature", "--workingBasisPrecision", "512"]


def quadratic_form(M, v):
    return sum(M[a][b] * v[a] * v[b] for a in range(len(v)) for b in range(len(v)))


def point(center, axes, u):
    return [c + sum(x * axis[i] for x, axis in zip(u, axes)) for i, c in enumerate(center)]


def region(M, center, axes):
    """R of the program's header, from its definition as a quadratic form in (u, 1)"""
    n = len(center)
    zero = [F(0)] * n
    columns = [*axes, *[zero] * (n - 1 - len(axes)), center]

    def V(i, j):
        return sum(columns[i][a] * M[a][b] * columns[j][b] for a in range(n) for b in range(n))

    half = V(n - 1, n - 1) / 2
    return [[V(i, j) + (0 if i != j else half if i < n - 1 else -half) for j in range(n)] for i in range(n)]


def request(center, axes=None):
    fields = {"center": list(map(str, center))}
    if axes is not None:
        fields["axes"] = [list(map(str, axis)) for axis in axes]
    return json.dumps(fields) + "\n"


def exact(q):
    """A decimal with more digits than the solves have"""
    digits = round(q * 10**200)
    return f"{digits}e-200"


def block(rows, **fields):
    return {**fields, "DampedRational": {"constant": "1", "base": "0.5", "poles": []}, "polynomials": rows}


def feasibility_program(M_1, M_y, label="ope"):
    """Is there a y with M = M_1 + y M_y >= 0, y (1 + x^2) >= 0 and y + x^2 >= 0?"""
    n = len(M_1)
    matrix = block([[[[exact(M_1[i][j])], [exact(M_y[i][j])]] for j in range(n)] for i in range(n)], label=label)
    bounds = [block([[[["0"], ["1", "0", "1"]]]], label="line"), block([[[["0", "0", "1"], ["1"]]]])]
    return {"objective": ["0", "0"], "normalization": ["1", "0"],
            "PositiveMatrixWithPrefactorArray": [*bounds, matrix, bounds[1]]}


class Tests:
    def __init__(self, build, launcher, folder, basis):
        self.build, self.launcher, self.folder, self.basis = build, launcher, folder, basis
        self.count = 0

    def convert(self, name, *programs):
        inputs = []
        for i, program in enumerate(programs):
            path = self.folder / f"{name}_{i}.json"
            path.write_text(json.dumps(program))
            inputs.append(path)
        listed = self.folder / f"{name}.nsv"
        listed.write_text("\0".join(map(str, inputs)))
        subprocess.run([self.build / "pmp2sdp", "-i", listed, "-o", self.folder / name, "-p", "512", *self.basis],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=60)
        return self.folder / name

    def command(self, program, sdp, *options, launcher=None):
        self.count += 1
        self.out = self.folder / f"out{self.count}"
        precision = [] if any(str(option).startswith("--precision=") for option in options) else ["--precision=512"]
        checkpoint = [] if "-c" in options else ["-c", self.out / "ck"]
        # The program writes the log itself: mpirun of Open MPI 5.0.11 mixes it into the replies
        self.log = self.folder / f"log{self.count}"
        to_file = ["sh", "-c", 'exec "$@" 2>> "$0"', self.log] if program == "ope_oracle" else []
        return [*(self.launcher if launcher is None else launcher), *to_file, self.build / program, "-s", sdp, "-o", self.out,
                *checkpoint, *precision, *options]

    def ask(self, sdp, text, *options, matrix="ope", code=0, launcher=None):
        """The header, the replies and the log"""
        result = subprocess.run(self.command("ope_oracle", sdp, "--opeMatrix", matrix, *options, launcher=launcher),
                                input=text, text=True, capture_output=True, timeout=300)
        log = self.log.read_text()
        assert result.returncode == code, (result.returncode, result.stdout, result.stderr, log)
        return list(map(json.loads, result.stdout.splitlines())), log

    def solve(self, sdp, *options):
        subprocess.run(self.command("sdpb", sdp, *options), check=True, stdout=subprocess.DEVNULL, timeout=120)
        return json.loads((self.out / "out.json").read_text())

    @contextlib.contextmanager
    def live(self, sdp, *options):
        """Without a launcher, which would read the output itself"""
        command = self.command("ope_oracle", sdp, "--opeMatrix", "ope", *JUMPS, *options, launcher=[])
        log = self.log
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as process:
            def receive():
                assert select.select([process.stdout], [], [], 60)[0], "no reply"
                line = process.stdout.readline()
                assert line, "The program ended without a reply:\n" + log.read_text()
                return json.loads(line)

            def send(text):
                process.stdin.write(text)
                process.stdin.flush()

            try:
                assert receive()["size"] == 2
                yield process, send, receive, log
            finally:
                if process.poll() is None:
                    process.kill()


def close(a, b, error="1e-30"):
    return abs(a - b) <= F(error) * max(1, abs(b))


def matrix_of(reply, key):
    M = [[F(x) for x in row] for row in reply[key]]
    assert M == [list(column) for column in zip(*M)], (key, "isn't symmetric")
    return M


def check_reply(reply, number, center, axes, answer, start):
    assert reply["number"] == number and reply["answered"] and reply["precision"] == 512, reply
    assert reply["request"] == json.loads(request(center, axes)), reply
    assert reply["terminateReason"] == answer, f"reply {number}: expected {answer}, got {reply['terminateReason']}"
    assert reply["start"] == start, f"reply {number}: expected start {start}, got {reply['start']}"
    assert F(reply["dualError" if answer == EXCLUDED else "primalError"]) < F("1e-18"), reply


def check_verdicts(tests, quick=False):
    """For y >= 0 the vector (1, t) has 3y - 1 + t y/2 - t^2 (4y + 1). At |t| <= 1/4 it is positive for y = 1, so
    excluded. At |t| >= 2 it is negative for all y >= 0, so allowed. The same is true for the ellipsoids below."""
    M_1, M_y = [[F(-1), F(0)], [F(0), F(-1)]], [[F(3), F(1, 4)], [F(1, 4), F(-4)]]
    cases = [([F(1), F(t)], None, abs(F(t)) < 1) for t in ("0", "2", "1/8", "-2", "-1/8", "3", "1/4", "-3", "-1/4", "4")]
    cases += [([F(1), F(t)], axes, t == 0) for t in (0, 3) for axes in ([[F(0), F(1, 8)]], [[F(1, 9), F(-1, 8)]], [])]
    # The length of the vector doesn't matter
    cases += [([10**12 * x for x in center], axes and [[10**12 * x for x in axis] for axis in axes], excluded)
              for center, axes, excluded in cases[-6:-4]]
    if quick:
        # One excluded and one allowed, in both orders and against separate cold solves.
        cases = cases[:2]
    sdp = tests.convert("program", feasibility_program(M_1, M_y))
    random.seed(1)

    def check(order):
        (header, *replies), log = tests.ask(sdp, "".join(request(*case[:2]) for case in order), *JUMPS)
        assert header == {"opeMatrix": "ope", "size": 2} and len(replies) == len(order), replies
        for i, (reply, (center, axes, excluded)) in enumerate(zip(replies, order)):
            check_reply(reply, i + 1, center, axes, EXCLUDED if excluded else ALLOWED, "warm_start" if i else "cold")
            M = matrix_of(reply, "M")
            y = (M[0][0] + 1) / 3
            assert all(close(M[a][b], M_1[a][b] + y * M_y[a][b]) for a in (0, 1) for b in (0, 1)), reply
            if excluded:
                axes = axes or []
                assert quadratic_form(M, center) >= 0
                for _ in range(20):
                    u = [F(random.uniform(-3, 3)) for _ in axes]
                    assert (quadratic_form(M, point(center, axes, u))
                            >= (1 - sum(x * x for x in u)) * quadratic_form(M, center) / 2)
        assert "Start ope_oracle" in log and str(sdp) in log, log
        assert json.loads((tests.out / "out.json").read_text())["terminateReason"] == replies[-1]["terminateReason"]

    check(cases)
    check(cases[::-1])
    for i, (center, axes, excluded) in enumerate(cases):
        check([cases[i]])
        ordinary = tests.convert(f"ordinary{i}", feasibility_program(*(region(M, center, axes or []) for M in (M_1, M_y))))
        assert tests.solve(ordinary, *JUMPS)["terminateReason"] == (EXCLUDED if excluded else ALLOWED)
    return sdp


def known_optimum(tests):
    """test/data/ope_oracle/README.md"""
    sdp = tests.convert("optimum", *(json.loads((DATA / name).read_text()) for name in ("matrix.json", "bounds.json")))
    # The same vector in two lengths: P is the sum of lambda lambda^T, so it doesn't change
    output, _ = tests.ask(sdp, request([1, -1]) + request([-3, 3], []))
    check_optimum(output)
    # The first file belongs to another writer. Skip its number and
    # retire only the first of our three generations, on every rank.
    ck = tests.folder / "retention"
    ck.mkdir()
    foreign = ck / "checkpoint_1_0"
    foreign.write_text("unrelated")
    replies, _ = tests.ask(sdp, request([1, -1]) * 3, "-c", ck)
    assert len(replies) == 4 and all(r["answered"] for r in replies[1:]), replies
    assert foreign.read_text() == "unrelated"
    assert not list(ck.glob("checkpoint_2_*"))
    for generation in (3, 4):
        assert (ck / f"checkpoint_{generation}_0").is_file()
    metadata = json.loads((ck / "checkpoint.json").read_text())
    assert (metadata["backup"], metadata["current"]) == (3, 4)
    # The input matrix and its dual must be in the original units even
    # when the converter scales the constraint and its basis differently.
    for weight in ("2", "0.375"):
        matrix, bounds = (json.loads((DATA / name).read_text()) for name in ("matrix.json", "bounds.json"))
        matrix["PositiveMatrixWithPrefactorArray"][0]["sampleScalings"] = [weight]
        weighted = tests.convert("weighted" + weight, matrix, bounds)
        replies, _ = tests.ask(weighted, request([1, -1]) + request([-3, 3], []))
        check_optimum(replies)
    # A launcher can return success after losing the last reply.
    try:
        check_optimum(output[:-1])
    except AssertionError:
        pass
    else:
        raise AssertionError("accepted a truncated optimum stream")
    return sdp


def check_optimum(output):
    assert len(output) == 3 and output[0] == {"opeMatrix": "ope", "size": 2}, output
    y = F(29, 27), F(-2)
    entries = {(0, 0): (3, F(1, 2), -2), (0, 1): (F(-5, 4), 4, F(3, 4)), (1, 1): (5, -6, F(3, 2))}
    for number, reply in enumerate(output[1:], 1):
        assert reply["number"] == number and reply["answered"], reply
        assert reply["terminateReason"] == "PrimalDualOptimal", reply
        M, P = matrix_of(reply, "M"), matrix_of(reply, "P")
        for (a, b), (one, first, second) in entries.items():
            assert close(M[a][b], one + first * y[0] + second * y[1], "1e-25"), reply
            assert close(P[a][b], F(2, 27) * (1 if a == b else -1), "1e-25"), reply
        for key in ("primalObjective", "dualObjective"):
            assert close(F(reply[key]), F(56, 27), "1e-25"), reply


def binary_retry(tests, sdp):
    """A singular initial matrix forces another request at both precisions."""
    ck = tests.folder / "ladder/working_basis/ck"
    for bits in (160, 256):
        result = tests.solve(sdp, "-c", ck, f"--precision={bits}", "--initialMatrixScalePrimal=0",
                             "--maxIterations=0")
        assert result["terminateReason"] == "HigherPrecisionNeeded", result
    checkpoint = json.loads((ck / "checkpoint.json").read_text())
    retry = json.loads((ck / "higher_precision/request.json").read_text())
    assert checkpoint["current"] == retry["generation"] == 2
    assert checkpoint["element_bits"] == retry["precision"] == 256


def nested_start(tests, working):
    """The region solver starts from the cold solve in a subtree of its own checkpoint."""
    ck = tests.folder / "region/ck"
    start = ck / "working_basis/ck/home"
    result = tests.solve(working, "-c", start.parent, "--precision=256")
    assert result["terminateReason"] == "PrimalDualOptimal", result
    original = tests.folder / "original"
    subprocess.run([tests.build / "pmp2sdp", "-i", working.with_suffix(".nsv"), "-o", original,
                    "-p", "512", "--encodingPoints", "poleQuadrature"], check=True, stdout=subprocess.DEVNULL)
    replies, _ = tests.ask(original, request([1, -1]) * 2, "-c", ck, "-i", start, "--precision=256")
    assert replies[1]["start"] == str(start) and replies[2]["start"] == "warm_start", replies
    check_optimum(replies)
    assert (start / "checkpoint.json").is_file() and (ck / "checkpoint.json").is_file()


def few_bits(tests, sdp):
    """Too few bits: no answer, and the state for a run with more"""
    (_, *replies), _ = tests.ask(sdp, request([1, -1]) * 2, "--precision=64")
    assert len(replies) == 1 and not replies[0]["answered"], replies
    assert replies[0]["terminateReason"] == "HigherPrecisionNeeded" and replies[0]["precision"] == 64, replies
    (_, *replies), _ = tests.ask(sdp, request([1, -1]) * 2, "-i", tests.out / "ck/higher_precision/iterate")
    assert len(replies) == 2, replies
    for reply in replies:
        assert reply["terminateReason"] == "PrimalDualOptimal" and close(F(reply["primalObjective"]), F(56, 27), "1e-25"), reply


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def solve_linear(rows, right):
    """rows x = right, exactly; the free components of x are 0"""
    system, pivots = [[*row, r] for row, r in zip(rows, right)], []
    for i, row in enumerate(system):
        column = next(j for j, x in enumerate(row[:-1]) if x)
        pivots.append(column)
        system[i] = row = [x / row[column] for x in row]
        for k, other in enumerate(system):
            if k != i:
                system[k] = [x - other[column] * p for x, p in zip(other, row)]
    x = [F(0)] * len(rows[0])
    for row, column in zip(system, pivots):
        x[column] = row[-1]
    return x


def mean_is_inside(tests):
    """M is negative, so every ellipsoid is allowed. The mean of the solution, P w / w.P w with w.center = 1 and
    w.axis = 0, is in the ellipsoid"""
    random.seed(2)

    def number():
        return F(random.randint(-20, 20), 10)

    n = 4
    factor = [[number() for _ in range(n)] for _ in range(n)]
    M_1 = [[F(-(i == j)) for j in range(n)] for i in range(n)]
    M_y = [[-dot(factor[i], factor[j]) for j in range(n)] for i in range(n)]
    sdp = tests.convert("negative", feasibility_program(M_1, M_y))
    ellipsoids = [([number() for _ in range(n)], [[number() / 5 for _ in range(n)] for _ in range(k % n)])
                  for k in range(12)]
    (_, *replies), _ = tests.ask(sdp, "".join(request(*ellipsoid) for ellipsoid in ellipsoids), *JUMPS)
    for i, (reply, (center, axes)) in enumerate(zip(replies, ellipsoids)):
        check_reply(reply, i + 1, center, axes, ALLOWED, "warm_start" if i else "cold")
        P = matrix_of(reply, "P")
        w = solve_linear([center, *axes], [F(1)] + [F(0)] * len(axes))
        mean = [dot(row, w) / quadratic_form(P, w) for row in P]
        offset = [m - c for m, c in zip(mean, center)]
        u = solve_linear([[dot(a, b) for b in axes] for a in axes], [dot(a, offset) for a in axes]) if axes else []
        assert all(close(x, y, "1e-60") for x, y in zip(point(center, axes, u), mean)), reply
        assert dot(u, u) <= 1, (float(dot(u, u)), reply)


def bad_requests(tests, sdp):
    """Each has an error in reply, and the next one is answered"""
    bad = {
        json.dumps({"center\0extra": ["1", "0"]}): "unknown field",
        '{"center":["1","0"]': "not JSON", "": "not JSON", "[]": "not a JSON object", "{}": 'no field "center"',
        '{"center":["1","0"]} {}': "not JSON", '{"centre":["1","0"]}': 'unknown field "centre"',
        '{"center":["1","0"],"center":["1","0"]}': 'two fields "center"', '{"center":["1"]}': "center has 1 components, not 2",
        '{"center":[1,0]}': "center[0] is not a string", '{"center":["1","x"]}': 'center[1] is not a number: "x"',
        '{"center":["1","1/0"]}': "center[1] has the denominator 0", '{"center":["0","0/3"]}': "the center is 0",
        '{"center":["1","0"],"axes":["1"]}': "axes[0] is not an array",
        '{"center":["1","0"],"axes":[["1"]]}': "axes[0] has 1 components, not 2",
        '{"center":["1","0"],"axes":[["1","0"],["0","1"]]}': "2 axes, more than 1",
        '{"center":["1","0"],"axes":{}}': "axes is not an array"}
    good = '{"center": ["1e0", "+0"]}'.replace("+", "-")
    (_, *replies), _ = tests.ask(sdp, "".join(f"{line}\n{good}\n" for line in bad), *JUMPS)
    assert len(replies) == 2 * len(bad), replies
    for i, message in enumerate(bad.values()):
        error, answer = replies[2 * i:2 * i + 2]
        assert error["number"] == 2 * i + 1 and message in error["error"] and len(error) == 2, (message, error)
        assert answer["number"] == 2 * i + 2 and answer["terminateReason"] == EXCLUDED, answer
        assert answer["request"] == json.loads(good), answer


def wrong_command_lines(tests, sdp):
    matrix = json.loads((tests.folder / "program_0.json").read_text())
    matrix["PositiveMatrixWithPrefactorArray"][2]["label"] = "ope\0other"
    try:
        tests.convert("null_label", matrix)
    except subprocess.CalledProcessError as error:
        assert error.returncode == 1 and b"a null character" in error.stderr, error.stderr
    else:
        raise AssertionError("converted a label containing a null character")
    control = sdp / "control.json"
    original = control.read_text()
    changed = json.loads(original)
    next(b for b in changed["problem"]["blocks"] if b.get("label") == "ope")["label"] = "ope\0other"
    try:
        control.write_text(json.dumps(changed))
        output, log = tests.ask(sdp, request([1, 0]), code=1, launcher=[])
        assert not output and "a null character" in log, log
    finally:
        control.write_text(original)
    labels = "Matrices of constants with a label: ope"
    twice = json.loads((tests.folder / "program_0.json").read_text())
    twice["PositiveMatrixWithPrefactorArray"][1]["label"] = "ope"
    twice = tests.convert("twice", twice)
    output, log = tests.ask(twice, request([1, 0]), code=1, launcher=[])
    assert not output and "Matrices 1 and 2 of" in log and "both have the label 'ope'" in log, log
    for matrix, message in {"other": labels, "": labels, "line": "isn't constant"}.items():
        output, log = tests.ask(sdp, request([1, 0]), matrix=matrix, code=1, launcher=[])
        assert not output and message in log, log
    for arguments, message in (([], "opeMatrix"), (["--opeMatrix=ope", "--blockCoefficients=x"], "blockCoefficients")):
        result = subprocess.run(tests.command("ope_oracle", sdp, *arguments, launcher=[]), text=True, capture_output=True,
                                stdin=subprocess.DEVNULL, timeout=60)
        assert result.returncode == 1 and message in tests.log.read_text() and not result.stdout, result
    sdpa = tests.folder / "problem.dat-s"
    sdpa.write_text("")
    assert "SDPA format" in tests.ask(sdpa, "", code=1, launcher=[])[1]
    text = subprocess.run([tests.build / "ope_oracle", "--help"], text=True, capture_output=True, timeout=60).stdout
    assert text.startswith("ope_oracle v") and "--opeMatrix" in text and "--maxRuntime" in text, text


def interrupted(tests, sdp):
    """The time limit and SIGTERM in the middle of many requests, with all processes. The next run goes on from the state
    with the first request that has no answer. mu grows when excluded and allowed requests alternate, here to 1e100 in 350
    requests, which would end the run before"""
    centers, options = [[F(1), F(0)], [F(1), F(2)]] * 5000, [*JUMPS, "--maxComplementarity=1e1000"]

    def check(replies, first, reason):
        """The number of answers. The last reply may have none"""
        answers = [reply for reply in replies if reply["answered"]]
        assert answers and answers == replies[:len(answers)] and len(replies) <= len(answers) + 1, replies
        for reply in answers:
            i = reply["number"] - 1
            assert reply["terminateReason"] == (ALLOWED if centers[first + i][1] else EXCLUDED), reply
        assert all(reply["terminateReason"] == reason for reply in replies[len(answers):]), replies[-1]
        return len(answers)

    def text(first, last):
        return "".join(map(request, centers[first:last]))

    (_, *replies), _ = tests.ask(sdp, text(0, None), *options, "--maxRuntime=3")
    done = check(replies, 0, "MaxRuntimeExceeded")
    assert done < len(centers) and not replies[-1]["answered"], replies[-1]
    state = tests.out / "ck"

    # Interrupt the launcher while it is forwarding replies.
    requests, output = tests.folder / "interrupted.requests", tests.folder / "interrupted.output"
    requests.write_text(text(done, None))
    with requests.open() as stdin, output.open("w") as stdout:
        process = subprocess.Popen(tests.command("ope_oracle", sdp, "--opeMatrix", "ope", *options, "-i", state),
                                   stdin=stdin, stdout=stdout)
        try:
            deadline = time.monotonic() + 60
            while output.read_text().count("\n") < 5:
                assert process.poll() is None and time.monotonic() < deadline, tests.log.read_text()
                time.sleep(0.01)
            process.send_signal(signal.SIGTERM)
            assert process.wait(timeout=60) != 0, tests.log.read_text()
        finally:
            if process.poll() is None:
                process.kill()
    # After SIGTERM mpirun can stop forwarding in the middle of a line.
    # Retry from the first request without a complete, newline-terminated reply.
    header, *replies = map(json.loads, output.read_text().split("\n")[:-1])
    assert header == {"opeMatrix": "ope", "size": 2}, header
    for number, reply in enumerate(replies, 1):
        assert reply["number"] == number, reply
    first, done = done, done + check(replies, done, "SIGTERM_Received")
    assert first + 4 <= done < len(centers), (first, done)
    (_, *replies), _ = tests.ask(sdp, text(done, done + 2), *options, "-i", tests.out / "ck")
    assert check(replies, done, None) == 2, replies


def ends(tests, sdp):
    """How a run ends, and which state it leaves"""
    excluded, allowed = [F(1), F(0)], [F(1), F(2)]
    # Without an answer the run ends, with a state as after sdpb. Without the launcher, since tests.live() starts from it
    # with one process, and a binary state is only for the number of processes that wrote it
    text = request(excluded) + request(allowed)
    for options, has_state in (([], True), (["--noFinalCheckpoint"], False)):
        (_, reply), _ = tests.ask(sdp, text, *JUMPS, "--maxRuntime=0", *options, launcher=[])
        assert not reply["answered"] and reply["terminateReason"] == "MaxRuntimeExceeded", reply
        assert (tests.out / "ck/checkpoint.json").is_file() == has_state
        state = tests.out / "ck" if has_state else state
    # The limit on the iterations is for each request
    (_, *replies), log = tests.ask(sdp, text, *JUMPS, "--verbosity=2")
    # The first direction after changing the OPE vector uses the previous estimate.
    solves = log.split("Initialize SDP solver")[1:]
    assert len(solves) == 2, log
    for solve, expected in zip(solves, ("(full precision)", "(estimated ")):
        directions = [line for line in solve.splitlines() if "Right bits of the search direction" in line]
        assert directions and expected in directions[0], (expected, directions)
    limit = max(reply["iterations"] for reply in replies)
    assert sum(reply["iterations"] for reply in replies) > limit > 1
    assert len(tests.ask(sdp, text, *JUMPS, f"--maxIterations={limit}")[0]) == 3
    (_, reply), _ = tests.ask(sdp, text, *JUMPS, "--maxIterations=1")
    assert reply["terminateReason"] == "MaxIterationsExceeded" and not reply["answered"], reply
    summary = json.loads((tests.out / "out.json").read_text())
    for field in ("primalError", "dualError"):
        assert reply[field] == summary[field], (field, reply[field], summary[field])
    # No solve goes on from a state with mu above the limit, but one starts cold beside it. A cold start has mu = 1e40
    limit, above = "--maxComplementarity=1e39", tests.folder / "above_the_limit"
    for start, options, center, reason in (("cold", [limit], allowed, "MaxComplementarityExceeded"),
                                           ("state", [limit], allowed, "MaxComplementarityExceeded"),
                                           ("state", [limit], excluded, "MaxComplementarityExceeded"),
                                           ("cold", ["-i", ""], allowed, ALLOWED)):
        (_, reply), _ = tests.ask(sdp, request(center), *JUMPS, *options, "-c", above)
        assert reply["terminateReason"] == reason and reply["answered"] == (reason == ALLOWED), reply
        assert reply["start"] == ("cold" if start == "cold" else str(above)), reply
    # The input ends in a line
    output, log = tests.ask(sdp, request(excluded)[:-1], *JUMPS, code=1, launcher=[])
    assert len(output) == 1 and "ends inside a line" in log, log

    # From a state, one request after the other's reply. The SDP isn't read again
    moved = shutil.copytree(sdp, tests.folder / "moved")
    with tests.live(moved, "-i", state) as (process, send, receive, log):
        shutil.rmtree(moved)
        for number, center in enumerate((excluded, allowed, excluded), 1):
            send(request(center))
            check_reply(receive(), number, center, None, ALLOWED if center == allowed else EXCLUDED,
                        str(state) if number == 1 else "warm_start")
            assert (tests.out / "ck/home/checkpoint.json").is_file() == bool(tests.basis)
        # SIGTERM while it waits
        process.send_signal(signal.SIGTERM)
        assert process.wait(timeout=30) == signal.SIGTERM, log.read_text()
        assert process.stdout.read() == ""

    def in_a_solve(process, log):
        deadline = time.monotonic() + 30
        while "Start iteration " not in log.read_text():
            assert process.poll() is None and time.monotonic() < deadline, log.read_text()
            time.sleep(0.001)

    # The end of the input isn't the end of the solve
    with tests.live(sdp, "--verbosity=3") as (process, send, receive, log):
        send(request(excluded))
        in_a_solve(process, log)
        process.stdin.close()
        check_reply(receive(), 1, excluded, None, EXCLUDED, "cold")
        assert process.wait(timeout=30) == 0, log.read_text()
    # Nobody reads the replies
    with tests.live(sdp, "--verbosity=3", "--noFinalCheckpoint") as (process, send, receive, log):
        send(request(excluded))
        in_a_solve(process, log)
        process.stdout.close()
        assert process.wait(timeout=30) == signal.SIGTERM, log.read_text()
        assert (tests.out / "ck/checkpoint.json").is_file()


def main(build, *launcher, quick=False):
    for basis in ([], WORKING_BASIS):
        with tempfile.TemporaryDirectory() as folder:
            tests = Tests(Path(build).resolve(), launcher, Path(folder), basis)
            sdp = check_verdicts(tests, quick)
            if quick:
                print("ope_oracle: both verdicts passed", flush=True)
                continue
            optimum = known_optimum(tests)
            few_bits(tests, optimum)
            if basis:
                binary_retry(tests, optimum)
                nested_start(tests, optimum)
            mean_is_inside(tests)
            bad_requests(tests, sdp)
            wrong_command_lines(tests, sdp)
            interrupted(tests, sdp)
            ends(tests, sdp)
        print("ope_oracle: passed", "in a working basis" if basis else "in the original basis", flush=True)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("run the tests with Python assertions enabled (unset PYTHONOPTIMIZE and omit -O)")
    if sys.argv[1:2] == ["--quick"]:
        main(*sys.argv[2:], quick=True)
    else:
        main(*sys.argv[1:])

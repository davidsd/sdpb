#!/usr/bin/env python3
"""run.py <sdpb> [--only <regular expression>]: sdpb on SDPs whose answers are known exactly.

Each problem is made from its answer (known_answer.py), so no other solver and no stored table is needed. A solve passes if
it ends for the right reason and, where it claims something, the claim is true: both objectives equal the exact optimum to
25 digits, and the written x, X or y, Y solve the exact equations, are positive definite and have the objective that
was reported; at an optimum Tr(X Y) is zero too. An error is measured in the problem's units, never beside terms of x or y
that can cancel. Wrong solutions made by hand (wrong_points.py) show that these checks see them. The exit code has to fit the
reason. What SDPB can't do yet is listed in problems.py, KNOWN_GAPS, and is shown as a gap, which is no failure.

Solves by one process have one core each, and run side by side. Those by several processes share all cores, one after
another."""

import argparse
import json
import os
import queue
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from check_point import dual_point, primal_point, trace_XY
from known_answer import Problem
from problems import (
    CLAIMS,
    DAMAGES,
    MAX_ITERATIONS,
    NO_DUAL_POINT,
    NO_PRIMAL_POINT,
    OPTIMAL,
    REGULAR_ENDS,
    all_cases,
    known_gap,
    three_blocks,
    units,
    write_point,
)
import wrong_points

OPTIONS = {
    "precision": 256,
    "dualityGapThreshold": "1e-30",
    "primalErrorThreshold": "1e-30",
    "dualErrorThreshold": "1e-30",
    "maxComplementarity": "1e130",
    "maxIterations": 600,
    "writeSolution": "x,y,X,Y",
    "noFinalCheckpoint": None,
}
# Without this, on macOS, every solve has all cores, and they run one after another
CAN_CHOOSE_CORES = hasattr(os, "sched_setaffinity")
CORES = sorted(os.sched_getaffinity(0)) if CAN_CHOOSE_CORES else list(range(os.cpu_count()))
# SDPB refuses a process that would have one processor beside others
MOST_PROCESSES = max(1, min(6, len(CORES) // 2))
OBJECTIVE_ERROR, EQUATION_ERROR = Decimal("1e-25"), Decimal("1e-25")
SECONDS = 300  # for a solve. A crash inside malloc can leave a process that hangs


@dataclass(frozen=True)
class Sdpb:
    path: Path
    mpirun: str = "mpirun --oversubscribe --bind-to none"

    def command(self, processes):
        return [*self.mpirun.split(), "-n", processes, self.path]


class Too_Slow(Exception):
    """A solve that didn't end by itself. It never counts as passed, whatever it wrote"""


def run_on(cores, command):
    """What was printed, and the exit code"""
    if CAN_CHOOSE_CORES:
        os.sched_setaffinity(0, cores)  # of this thread, and so of the programs that it starts
    # A file and not a pipe, which a process left behind would keep open
    with tempfile.TemporaryFile("w+") as printed:
        program = subprocess.Popen(command, stdout=printed, stderr=subprocess.STDOUT)
        try:
            code = program.wait(SECONDS)
        except subprocess.TimeoutExpired:
            program.terminate()  # mpirun then ends its processes
            try:
                program.wait(10)
            except subprocess.TimeoutExpired:
                program.kill()
                program.wait()
            raise Too_Slow(f"stopped after {SECONDS} s") from None
        printed.seek(0)
        return printed.read(), code


def solve(sdpb, cores, sdp, out, options, processes):
    """The exit code, what was printed, and out.txt as a dictionary. sdpb has a thread for each core that it may use. An
    option without a value is None, and one of OPTIONS that isn't wanted False"""
    settings = {**OPTIONS, **options}
    command = sdpb.command(processes)
    command += ["--sdpDir", sdp, "--outDir", out, "--checkpointDir", out.with_suffix(".ck")]
    for name, value in settings.items():
        if value is not False:
            command += [f"--{name}"] + ([] if value is None else [value])
    text, code = run_on(cores, [str(c) for c in command])
    fields = {}
    if (out / "out.txt").exists():
        for line in (out / "out.txt").read_text().splitlines():
            name, equals, value = line.partition("=")
            if equals:
                fields[name.strip()] = value.strip().rstrip(";").strip('"')
    return code, text, fields


def what_went_wrong(text):
    """The exception's own words, which follow SDPB's announcement of it and the place in the code, or else the last line"""
    said = re.search(r"caught error message:\s*(?:in .* at \S+:\d+:\s*)?(\S.*)", text)
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return (said[1] if said else lines[-1] if lines else "nothing said")[:200]


def false_claims(problem, reason, fields, out):
    """What is wrong with the point that the solver wrote, given what it says about it"""
    optimal = reason == OPTIMAL
    for name in ("primal", "dual"):
        if reason not in CLAIMS[name]:
            continue
        reported = Decimal(fields[f"{name}Objective"])
        if optimal and abs(reported - problem.optimum) > OBJECTIVE_ERROR * max(1, abs(problem.optimum)):
            yield f"{name} objective is off by {abs(reported - problem.optimum):.1e} reported {reported}"
        try:
            point = primal_point(problem, out) if name == "primal" else dual_point(problem, out, optimal)
        except (OSError, ValueError) as error:
            yield f"the {name} point can't be read: {error}"
            continue
        if abs(reported - point.objective) > OBJECTIVE_ERROR * max(1, abs(reported)):
            yield f"the {name} point has the objective {point.objective:.5e}, not {reported:.5e}"
        if point.equations > EQUATION_ERROR:
            yield f"the {name} equations are off by {point.equations:.1e} in the problem's units"
        if point.least_pivot <= 0:
            yield f"the {name} matrices are not positive definite"
    if optimal:
        try:
            trace = trace_XY(problem, out)
        except (OSError, ValueError):
            return  # said above
        if abs(trace) > OBJECTIVE_ERROR * max(1, abs(problem.optimum)):
            yield f"Tr(X Y) is {trace:.1e} at the optimum"


def check(sdpb, cores, folder, case, processes):
    problem = case.make()
    problem.write(folder / "sdp")
    out, options = folder / "out", dict(case.options)
    if case.start:
        write_point(folder / "start", *case.start)
        options["initialCheckpointDir"] = folder / "start"
    code, text, fields = solve(sdpb, cores, folder / "sdp", out, options, processes)
    reason = fields.get("terminateReason")
    if reason is None:
        return [f"exit {code} and no out.txt: {what_went_wrong(text)}"]
    if code != 0 or reason not in REGULAR_ENDS:
        return [f'exit {code} after "{reason}": {what_went_wrong(text)}']
    impossible = {NO_PRIMAL_POINT: "primal", NO_DUAL_POINT: "dual"}.get(case.end)
    if impossible:
        if reason in CLAIMS[impossible]:
            return [f'"{reason}", and there is {case.end}']
    elif reason != case.end:
        return [f'"{reason}" and not "{case.end}"']
    return list(false_claims(problem, reason, fields, out))


def check_written(folder, problem, point):
    """Whether the checks above tell a right solution from a wrong one"""
    wrong_points.write(folder / "out", point)
    fields = dict(zip(("primalObjective", "dualObjective"), point.objectives))
    found = list(false_claims(problem, OPTIMAL, fields, folder / "out"))
    if not point.faults:
        return found
    return [f'no check said "{fault}"' for fault in point.faults if not any(text.startswith(fault) for text in found)]


def check_damaged(sdpb, cores, folder, damage):
    three_blocks().write(folder / "sdp")
    damage(folder / "sdp")
    code, text, fields = solve(sdpb, cores, folder / "sdp", folder / "out", {}, 1)
    if fields:
        return [f'solved it: "{fields["terminateReason"]}"']
    return [] if code == 1 and "caught error message:" in text else [f"exit {code} without a message of its own"]


class Wrong_End(Exception):
    pass


def written(sdpb, cores, sdp, out, options, end=OPTIMAL):
    """What a solve wrote, by file, without times; and its table of steps, without their numbers"""
    code, text, fields = solve(sdpb, cores, sdp, out, options, 1)
    if code or fields.get("terminateReason") != end:
        raise Wrong_End(f'{out.name}: exit {code}, "{fields.get("terminateReason")}": {what_went_wrong(text)}')
    files = {path.name: path.read_text() for path in out.glob("*.txt") if path.name != "out.txt"}
    files["out.txt"] = {name: value for name, value in fields.items() if "time" not in name}
    steps = json.loads((out / "iterations.json").read_text())
    return files, [{name: value for name, value in step.items() if name not in ("iteration", "total_time", "iter_time")} for step in steps]


def differences(files, steps, other_files, other_steps):
    names = sorted(name for name in files.keys() | other_files.keys() if files.get(name) != other_files.get(name))
    if steps != other_steps:
        first = next((i for i, (one, other) in enumerate(zip(steps, other_steps), 1) if one != other), "the last")
        names.append(f"the table of steps, from step {first} on,")
    return [f"{name} differs" for name in names]


def check_threads(sdpb, folder):
    """The same solve on one core and on all of them: the same numbers in every file"""
    Problem(9, [(1, 9, 2)] * 30 + [(1, 32, 5), (1, 33, 5)], 20).write(folder / "sdp")
    try:
        one, several = (written(sdpb, cores, folder / "sdp", folder / f"cores-{len(cores)}", {}) for cores in (CORES[:1], CORES))
    except Wrong_End as error:
        return [str(error)]
    return differences(*one, *several)


def check_units(sdpb, cores, folder):
    """Usage.md: a loose threshold can hide the constraint in small units. Tightening it must recover 3."""
    problem = Problem.of_scalars([(2, 1, 0), (-1, -1, 0), (1, 0, 1)], [1, 1], 3, [0, -8, 0])
    problem.write(folder / "sdp")
    options = dict(precision=512, initialMatrixScalePrimal=1, initialMatrixScaleDual=1, noFinalCheckpoint=False)
    for name, threshold in (("loose", "1e-10"), ("tight", "1e-100")):
        options.update(dict.fromkeys(("primalErrorThreshold", "dualErrorThreshold", "dualityGapThreshold"), threshold))
        code, text, fields = solve(sdpb, cores, folder / "sdp", folder / name, options, 1)
        if code or fields.get("terminateReason") != OPTIMAL:
            return [f"{name}: no optimum, {what_went_wrong(text)}"]
        options["initialCheckpointDir"] = folder / "loose.ck"
    if "Loading binary checkpoint" not in text:
        return ["missing continuation"]
    return list(false_claims(problem, OPTIMAL, fields, folder / "tight"))


def check_restart(sdpb, cores, folder):
    """With --searchDirectionPrecision=full, a solve that is stopped after five steps and goes on from its checkpoint: the same
    numbers as without the stop"""
    three_blocks().write(folder / "sdp")
    full = {"searchDirectionPrecision": "full"}
    try:
        files, steps = written(sdpb, cores, folder / "sdp", folder / "whole", full)
        stop = {**full, "maxIterations": 5, "noFinalCheckpoint": False}
        _, first = written(sdpb, cores, folder / "sdp", folder / "stopped", stop, MAX_ITERATIONS)
        go_on = {**full, "initialCheckpointDir": folder / "stopped.ck"}
        files_after, rest = written(sdpb, cores, folder / "sdp", folder / "continued", go_on)
    except Wrong_End as error:
        return [str(error)]
    return differences(files, steps, files_after, first + rest)


def check_continued(sdpb, cores, folder, before, after, state, bits):
    """A solve that is stopped after five steps goes on from its binary or text state with another --searchDirectionPrecision or
    more bits: the end is right, and the solve takes about as many steps as one that has --searchDirectionPrecision=full all the
    time. The numbers of the steps differ: the first one after a start has full precision"""
    problem = three_blocks()
    problem.write(folder / "sdp")
    stop = {"searchDirectionPrecision": before, "maxIterations": 5, "noFinalCheckpoint": False, "writeSolution": "x,y,X,Y"}
    start = folder / ("stopped.ck" if state == "binary" else "stopped")
    go_on = {"searchDirectionPrecision": after, "initialCheckpointDir": start, "precision": bits}
    try:
        _, whole = written(sdpb, cores, folder / "sdp", folder / "whole", {"searchDirectionPrecision": "full"})
        _, first = written(sdpb, cores, folder / "sdp", folder / "stopped", stop, MAX_ITERATIONS)
        files, rest = written(sdpb, cores, folder / "sdp", folder / "continued", go_on)
    except Wrong_End as error:
        return [str(error)]
    faults = list(false_claims(problem, OPTIMAL, files["out.txt"], folder / "continued"))
    if abs(len(first + rest) - len(whole)) > 2:
        faults.append(f"{len(first)} + {len(rest)} steps, and {len(whole)} without the stop")
    for name, expected in (("stopped", before), ("continued", after)):
        used = json.loads((folder / name / "out.json").read_text())["searchDirectionPrecision"]
        if used != expected:
            faults.append(f"{name}/out.json says {used} for {expected}")
    return faults


def result(name, faults):
    """name, faults, and what is still to come if a known gap explains them"""
    gap = known_gap(name)
    if gap and not faults:
        return name, ["it passes, so it is no gap any more: take it out of KNOWN_GAPS in problems.py"], ""
    return name, faults, gap.what if gap and gap.explains(faults) else ""


def check_classifier(folder):
    """Both errors round to 1.0 in the log. Only 2 is the known wrong optimum."""
    case = next(c for c in units() if c.name.endswith("1e-80") and known_gap(c.name))
    errors = []
    for value, x, y, last, expected in (
        ("2", "1", "0.5", "0.5", True),
        ("1.99", "0.995", "0.49", "0.51", False),
    ):
        out = folder / value
        write_point(out, ("1.5", y), [(x, "1e-120", "0.5"), (0, "1e-120", "5e79"), (0, "1e-120", last)])
        fields = dict(primalObjective=value, dualObjective=value)
        faults = list(false_claims(case.make(), OPTIMAL, fields, out))
        if not faults or bool(result(case.name, faults)[2]) != expected:
            errors.append(f"wrong classification of optimum {value}: {faults}")
    return errors


def checks(sdpb, most_processes, only=""):
    """Result and wall seconds of each check, in the order of problems.py."""
    todo = [
        (f"{case.name}, {n} process{'es' if n > 1 else ''}", n, lambda cores, folder, case=case, n=n: check(sdpb, cores, folder, case, n))
        for case in all_cases()
        for n in case.processes
        if n <= most_processes
    ] + [
        (f"refuses {name}", 1, lambda cores, folder, damage=damage: check_damaged(sdpb, cores, folder, damage))
        for name, damage in DAMAGES.items()
    ] + [
        (f"check: {name}", 1, lambda cores, folder, rest=rest: check_written(folder, *rest))
        for name, *rest in wrong_points.cases()
    ] + [
        ("tighten thresholds in small units", 1, lambda cores, folder: check_units(sdpb, cores, folder)),
        ("check: known failures", 1, lambda cores, folder: check_classifier(folder)),
        ("stopped and continued, full", 1, lambda cores, folder: check_restart(sdpb, cores, folder)),
    ] + [
        (
            f"stopped and continued, {before} to {after}, {state} state, {bits} bits",
            1,
            lambda cores, folder, how=(before, after, state, bits): check_continued(sdpb, cores, folder, *how),
        )
        for before, after in (("reduced", "reduced"), ("reduced", "full"), ("full", "reduced"))
        for state in ("binary", "text")
        for bits in (OPTIONS["precision"], 512)
    ]
    if CAN_CHOOSE_CORES:
        todo += [(f"the same on 1 and {len(CORES)} cores", len(CORES), lambda cores, folder: check_threads(sdpb, folder))]
    free = queue.SimpleQueue()
    for core in CORES:
        free.put(core)

    def run(numbered, cores=None):
        number, (name, _, body) = numbered
        folder = Path(top) / str(number)
        folder.mkdir()
        core = None if cores else free.get()
        start = time.monotonic()
        try:
            faults = body(cores or [core], folder)
        except Too_Slow as error:
            faults = [str(error)]
        finally:
            if core is not None:
                free.put(core)
        # pool.map yields in input order, so only this worker knows how long its check took.
        return (*result(name, faults), time.monotonic() - start)

    todo = [each for each in todo if re.search(only, each[0])]
    alone = [(i, each) for i, each in enumerate(todo) if each[1] == 1]
    together = [(i, each) for i, each in enumerate(todo) if each[1] > 1]
    with tempfile.TemporaryDirectory() as top, ThreadPoolExecutor(len(CORES) if CAN_CHOOSE_CORES else 1) as pool:
        yield from pool.map(run, alone)
        for each in together:
            yield run(each, CORES)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sdpb", type=Path)
    parser.add_argument("--processes", type=int, default=MOST_PROCESSES, help="the most processes that a solve may have (here %(default)s)")
    parser.add_argument("--only", default="", help="the problems whose names contain this regular expression")
    parser.add_argument("--mpirun", default=Sdpb.mpirun, help="the command that starts the processes (%(default)s)")
    args = parser.parse_args()
    sdpb = Sdpb(args.sdpb.resolve(strict=True), args.mpirun)
    results = {"ok": 0, "gap": 0, "FAILED": 0}
    for name, faults, gap, seconds in checks(sdpb, args.processes, args.only):
        kind = "gap" if gap else "FAILED" if faults else "ok"
        results[kind] += 1
        print(f"{kind:6} {name}: {seconds:.3f} s" + (f", still to come: {gap}" if gap else ""), *faults, sep="\n       ", flush=True)
    if not sum(results.values()):
        parser.error(f"no checks match {args.only!r}")
    print(f"{results['ok']} ok, {results['gap']} known gaps, {results['FAILED']} FAILED")
    return 1 if results["FAILED"] else 0


if __name__ == "__main__":
    sys.exit(main())

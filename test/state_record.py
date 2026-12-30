#!/usr/bin/env python3
"""state_record.py [--quick | --approx-objective] [--mpirun=<launcher>] <pmp2sdp> <sdpb>

A saved state starts only the problem that it belongs to. Use --quick for three binary starts
or --approx-objective for just the nearby objectives.

Small programs are converted, solved and started from each other's states. A start that must be refused has to stop with
the entry of the record (src/sdpb/sdpb_util/Problem_Record.hxx) that differs. One that is allowed has to begin where the
state ended, at the optimum: it ends without an iteration, unless it is at another point.

The gate of the main line reads the lines that begin with "passed refuses", and "<number> failed" at the end."""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

MATRICES = "PositiveMatrixWithPrefactorArray"
POINTS = ["--encodingPoints", "poleQuadrature"]
WORKING_BASIS = [*POINTS, "--workingBasisPrecision", "512"]
COMPUTED = "Starting from a state: computed with"
SCALED = "changed to the SDP's scale in 1 blocks of degree 0"
OPTIMUM = "found primal-dual optimal solution"
ONLY_SIZES = "neither the state nor the SDP has a record of its problem, only the sizes were checked"
NO_RECORD = "has no record of its problem, and the other one has"


def edited(file, change):
    content = json.loads(file.read_text())
    change(content)
    file.write_text(json.dumps(content))


def record(file):
    return json.loads(file.read_text())["problem"]


class Tests:
    def __init__(self, mpirun, pmp2sdp, sdpb, folder, pool):
        self.mpirun, self.pmp2sdp, self.sdpb, self.folder, self.pool = mpirun.split(), pmp2sdp, sdpb, folder, pool
        self.starts, self.failures = [], []

    def run(self, processes, program, options):
        command = [*self.mpirun, "-n", processes, program, *options]
        result = subprocess.run([str(word) for word in command], cwd=self.folder, text=True, timeout=300,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        return result.returncode, result.stdout

    def check(self, what, condition, details=""):
        print("passed" if condition else "FAILED", what, flush=True)
        if not condition:
            self.failures.append(what)
            print(details)

    def convert(self, name, files, options=(), precision=512):
        """The new SDP. files: {file name: program, or the path of an existing file}, in the order of the blocks"""
        inputs, sdp = self.folder / f"{name}.input", self.folder / name
        inputs.mkdir()
        paths = []
        for file, program in files.items():
            if isinstance(program, Path):
                paths.append(program)
                continue
            paths.append(inputs / file)
            paths[-1].write_text(json.dumps(program))
        (inputs / "list.nsv").write_text("".join(f"{path}\0" for path in paths))
        code, log = self.run(2, self.pmp2sdp, ["-i", inputs / "list.nsv", "-o", sdp, "-p", precision,
                                               "--outputFormat", "json", *options])
        assert code == 0, log
        return sdp

    def solve(self, name, sdp, start=None, processes=1, precision=512, error="1e-40", written="x,y,X,Y", options=()):
        """The folder, with ck/ and out/, the exit code and the log"""
        folder = self.folder / name
        code, log = self.run(processes, self.sdpb, [
            "-s", sdp, "-c", folder / "ck", "-o", folder / "out", f"--precision={precision}",
            f"--writeSolution={written}",
            f"--dualityGapThreshold={error}", f"--primalErrorThreshold={error}", f"--dualErrorThreshold={error}",
            *(["-i", start] if start else []), *options])
        return folder, code, log

    def solved(self, name, sdp, **options):
        folder, code, log = self.solve(name, sdp, **options)
        self.check(f"solves {name}", code == 0 and OPTIMUM in log, log)
        return folder

    def refused(self, what, sdp, start, message, **options):
        def test(name):
            _, code, log = self.solve(name, sdp, start, **options)
            return f"refuses {what}", code != 0 and message in log, log

        self.starts.append(self.pool.submit(test, f"start{len(self.starts)}"))

    def accepted(self, what, sdp, start, message=COMPUTED, same_point=True, options=(), **settings):
        def test(name):
            limit = ["--maxIterations=0"] if same_point else []
            _, code, log = self.solve(name, sdp, start, error="1e-30", options=[*options, *limit], **settings)
            return f"starts {what}", code == 0 and message in log and OPTIMUM in log, log

        self.starts.append(self.pool.submit(test, f"start{len(self.starts)}"))

    def finish(self):
        for start in self.starts:
            self.check(*start.result())
        for what in self.failures:
            print("FAILED", what)
        print(f"{len(self.failures)} failed")
        return bool(self.failures)


def matrix(entries, poles=()):
    """A constraint. entries[r][c]: the polynomials, by their coefficients, that multiply z0, z1 and z2"""
    return {"DampedRational": {"constant": "1", "base": "0.5", "poles": [str(pole) for pole in poles]},
            "polynomials": [[[[str(number) for number in polynomial] for polynomial in vector] for vector in row]
                            for row in entries]}


def test_programs():
    """Maximize z1 - z2 / 2 with z0 + z1 / 4 + z2 / 8 = 1. The second matrix below keeps z1 and z2 bounded, so there is
    an optimum. Three matrices of polynomials, the first two of the same size, and one of constants (degree 0)."""
    twins = [matrix([[[[2, 0, 1], [0, 0, 1], [0, 1]]]], (-0.5, -1.2)),
             matrix([[[[3, 1, 1], [0, 1], [1, 0, -0.5]]]], (-0.5, -1.2))]
    diagonal, corner = [[1, 0, 1], [0], [0]], [[0], [0, 1], [1]]
    bounded = matrix([[diagonal, corner], [corner, diagonal]], (-0.3,))
    head = {"objective": ["0", "1", "-0.5"], "normalization": ["1", "0.25", "0.125"]}
    point_a = {**head, MATRICES: [matrix([[[[1], [0.3], [-0.5]]]])]}
    point_b = {**head, MATRICES: [matrix([[[[1000], [-200], [400]]]])]}
    return twins, bounded, point_a, point_b


def numbers(output, name):
    """The elements of a text file of a solution, without the line of its size"""
    return [Fraction(line) for line in (output / name).read_text().split("\n")[1:] if line]


def nearby_objectives(tests, sdps, states):
    """approx_objective uses the solution of one SDP for another one, whose block of degree 0 can have another scale"""
    def approximate(new_sdp, base=sdps["bound"]):
        code, log = tests.run(2, Path(tests.sdpb).with_name("approx_objective"), [
            "--precision=512", "--sdp", base, "--newSdp", new_sdp, "--solutionDir", states["bound"] / "out"])
        return code, log, {key: Fraction(value) for key, value in re.findall(r'"(\w*objective)": *"([^"]*)"', log)}

    code, log, expected = approximate(sdps["near_bound"])
    scaled_code, scaled_log, found = approximate(sdps["scaled_near_bound"])
    tests.check("changes the objective at a nearby point", code == 0 and expected and abs(expected["d_objective"]) > 1e-6,
                f"exit {code}\n{log}")
    tests.check("gives the same nearby objective with another scale of the block of degree 0",
                scaled_code == 0 and expected.keys() == found.keys()
                and all(abs(found[key] - expected[key]) <= 1e-30 for key in expected),
                f"exit {scaled_code}\n{log}\n{scaled_log}")
    code, log, _ = approximate(sdps["n"])
    tests.check("refuses a nearby SDP with another component left out", code != 0 and "leaves out of y" in log, log)

    def without_record(name):
        copy = shutil.copytree(sdps[name], tests.folder / (name + "_old"))
        edited(copy / "control.json", lambda control: control.pop("problem"))
        return copy

    base_without_record = without_record("bound")
    nearby_without_record = without_record("scaled_near_bound")
    for base, new in [(sdps["bound"], nearby_without_record),
                      (base_without_record, sdps["near_bound"]),
                      (base_without_record, sdps["scaled_near_bound"])]:
        code, log, result = approximate(new, base)
        tests.check(f"refuses one problem record for {base.name} and {new.name}",
                    code != 0 and NO_RECORD in log and not result, log)
    code, log, result = approximate(nearby_without_record, base_without_record)
    tests.check("warns about the scale when neither SDP has a record",
                code == 0 and result and log.count("the estimate may be wrong") == 1, log)


def few_digits(factor):
    """Changes a block's B and c to numbers that are exact also after the multiplication by factor, a power of 2"""
    def change(block):
        block["B"] = [[repr(float(f"{float(v):.6g}") * factor) for v in row] for row in block["B"]]
        block["c"] = [repr(float(f"{float(v):.6g}") * factor) for v in block["c"]]

    return change


def queue_binary_starts(tests, matching_sdp, other_normalization, checkpoint):
    tests.accepted("from a binary state", matching_sdp, checkpoint)
    tests.accepted("from a binary state on two processes", matching_sdp, checkpoint, processes=2)
    tests.refused("a state with another component left out", other_normalization, checkpoint,
                  "leaves out of y: 0 in the state, 1 in the SDP")


def check_layouts(tests, name, sdp, written):
    """Use all digits so a restart and an uninterrupted solve take the same kind of step."""
    options = ["--searchDirectionPrecision=full"]
    whole = tests.solved(name, sdp, written=written, options=options)
    reference = json.loads((whole / "out/iterations.json").read_text())
    for writers in (1, 2):
        cut, code, log = tests.solve(f"{name}_cut_{writers}", sdp, processes=writers, written=written,
                                     options=[*options, "--maxIterations=5"])
        tests.check(f"{name} stops after five steps on {writers}", code == 0 and "maxIterations exceeded" in log, log)
        first = json.loads((cut / "out/iterations.json").read_text())
        for readers in (1, 2):
            after, code, log = tests.solve(f"{name}_{writers}_{readers}", sdp, cut / "ck", processes=readers,
                                           written=written, options=options)
            label = f"{name} from {writers} to {readers} processes"
            if code or OPTIMUM not in log or "Loading binary checkpoint" not in log:
                tests.check(label, False, log)
                continue
            steps = first + json.loads((after / "out/iterations.json").read_text())
            tests.check(f"{label}, same step count", len(first) == 5 and len(steps) == len(reference) > 5)
            # Reductions in a different order can change the last digits.
            error = max(abs(a - b) / max(1, abs(a), abs(b))
                        for row, exact in zip(steps, reference)
                        for key in ("mu", "P-obj", "D-obj", "P-step", "D-step")
                        for a, b in [(Fraction(row[key]), Fraction(exact[key]))])
            tests.check(f"{label}, {len(steps)} steps, largest scaled difference {float(error):.2g}",
                        error < Fraction(1, 10**30))
    check_broken_layouts(tests, name, sdp, cut / "ck", written)
    if name == "sdpa":
        # truss1 blocks 0 and 1 are the same size. Swapping just their labels
        # preserves sorted headers, complete coverage and all matrix sizes.
        swapped = Path(shutil.copytree(cut / "ck", tests.folder / "swapped_labels"))
        for rank in (0, 1):
            path = swapped / f"checkpoint_1_{rank}"
            header, data = path.read_bytes().split(b"\n", 1)
            prefix, ids = header.split(b", blocks ")
            first, others = ids.split(b" ", 1)
            assert first == str(1 - rank).encode()
            path.write_bytes(prefix + f", blocks {rank} ".encode() + others + b"\n" + data)
        for readers in (1, 2):
            tests.refused(f"swapped labels on {readers} processes", sdp, swapped, "checkpoint_1_0",
                          processes=readers, written=written)


def check_broken_layouts(tests, name, sdp, checkpoint, written):
    """The bad file is not the file of the only reader."""
    filename = "checkpoint_1_1"
    earlier, code, log = tests.solve(f"{name}_earlier", sdp, processes=2, written=written,
                                     options=["--maxIterations=3"])
    tests.check("earlier generation for the mixed save", code == 0 and "maxIterations exceeded" in log, log)
    original = (checkpoint / filename).read_bytes()
    header, data = original.split(b"\n", 1)
    prefix, indices = header.split(b", blocks ")
    blocks = indices.split()
    for fault, contents in [
        ("absent", None),
        ("truncated", original[:-1]),
        ("mixed", (earlier / "ck" / filename).read_bytes()),
        ("duplicate", header + b" " + blocks[-1] + b"\n" + data),
        ("omitted", prefix + b", blocks " + b" ".join(blocks[:-1]) + b"\n" + data),
    ]:
        damaged = Path(shutil.copytree(checkpoint, tests.folder / f"{name}_{fault}"))
        if contents is None:
            (damaged / filename).unlink()
        else:
            (damaged / filename).write_bytes(contents)
        tests.refused(f"{name} {fault} checkpoint data", sdp, damaged, filename, written=written)


def scale_constant_block(sdp):
    """Multiply the rows of the block of degree 0 by 2^7 and update its record."""
    edited(sdp / "block_data_3.json", few_digits(128))
    edited(sdp / "control.json", lambda control: control["problem"]["blocks"][3].update(
        scale_log2=control["problem"]["blocks"][3]["scale_log2"] - 7))


def main(*arguments, pool, part=None):
    tests = Tests(*arguments, pool)
    folder, check, refused, accepted = tests.folder, tests.check, tests.refused, tests.accepted
    twins, bounded, point_a, point_b = test_programs()
    continuum = {MATRICES: [*twins, bounded]}
    program_a = {"continuum.json": continuum, "point.json": point_a}
    program_b = {"continuum.json": continuum, "point.json": point_b}
    # The largest component of the normalization is another one
    program_n = {"continuum.json": continuum, "point.json": {**point_a, "normalization": ["0.25", "1", "0.125"]}}
    if part == "--quick":
        a = tests.convert("a", program_a, POINTS)
        n = tests.convert("n", program_n, POINTS)
        queue_binary_starts(tests, a, n, tests.solved("solved_a", a) / "ck")
        return tests.finish()
    feasible = {"continuum.json": continuum, "point.json": {**point_a, "objective": ["0", "0", "0"]}}
    # The twins in both orders, in one file with labels and in two files without
    halves = {f"half{i}.json": {MATRICES: [twin]} for i, twin in enumerate(twins)}
    labeled = [{"label": label, **twin} for label, twin in zip(("first", "second"), twins)]
    sector = {f"half{i}.json": {MATRICES: [{"label": "sector", **twin}]} for i, twin in enumerate(twins)}
    point = {"point.json": {**point_a, MATRICES: [bounded, *point_a[MATRICES]]}}

    # Here the matrix of constants bounds the objective
    bound = {name: {"continuum.json": continuum,
                    "point.json": {**point_a, MATRICES: [matrix([[[[1], [-2 + change], [0.5 - change]]]])]}}
             for name, change in (("bound", 0), ("near_bound", 2**-13), ("scaled_near_bound", 2**-13))}

    conversions = {
        "a": (program_a, POINTS), "b": (program_b, POINTS), "n": (program_n, POINTS), "a768": (program_a, POINTS, 768),
        "sample_points": (program_a,), "few_digits": (program_a, POINTS), "scaled": (program_a, POINTS),
        "old": (program_a, POINTS), "renamed": ({"other.json": continuum, "point.json": point_a}, POINTS),
        "halves": ({**halves, **point}, POINTS), "swapped": ({**dict(reversed(halves.items())), **point}, POINTS),
        "labeled": ({"twins.json": {MATRICES: labeled}, **point}, POINTS),
        "swapped_labeled": ({"twins.json": {MATRICES: labeled[::-1]}, **point}, POINTS),
        "same_label": ({**sector, **point}, POINTS),
        "swapped_same_label": ({**dict(reversed(sector.items())), **point}, POINTS),
        "framed": (program_a, WORKING_BASIS), "framed768": (program_a, WORKING_BASIS, 768),
        **{name: (program, POINTS) for name, program in bound.items()},
        "measured": (feasible, WORKING_BASIS), "measured768": (feasible, WORKING_BASIS, 768),
    }
    if part == "--approx-objective":
        conversions = {name: conversions[name] for name in ("n", *bound)}
    sdps = dict(zip(conversions, pool.map(lambda item: tests.convert(item[0], *item[1]), conversions.items())))
    edited(sdps["near_bound"] / "block_data_3.json", few_digits(1))
    scale_constant_block(sdps["scaled_near_bound"])
    if part == "--approx-objective":
        nearby_objectives(tests, sdps, {"bound": tests.solved("solved_bound", sdps["bound"])})
        return tests.finish()

    a = sdps["a"]
    scales = {name: record(sdps[name] / "control.json")["blocks"][3]["scale_log2"] for name in ("a", "b")}
    edited(sdps["few_digits"] / "block_data_3.json", few_digits(1))
    scale_constant_block(sdps["scaled"])
    edited(sdps["old"] / "control.json", lambda control: control.pop("problem"))

    solves = {"a": {}, "few_digits": {}, "halves": {}, "labeled": {}, "same_label": {}, "framed": {}, "old": {},
              "measured": {}, "bound": {}}
    states = dict(zip(solves, pool.map(lambda item: tests.solved(f"solved_{item[0]}", sdps[item[0]], **item[1]),
                                       solves.items())))
    binary, text = states["a"] / "ck", states["a"] / "out"

    # What the converter and the solver write
    expected = {**record(a / "control.json"), "sdp": str(a)}
    check("saves the record with a binary state", record(binary / "checkpoint.json") == expected)
    check("saves the record with a text state", record(text / "problem.json") == expected)
    check("saves no record for an SDP without one", not (states["old"] / "out/problem.json").exists()
          and "problem" not in json.loads((states["old"] / "ck/checkpoint.json").read_text()))
    for name in ("a", "framed", "measured"):
        first, second = (record(sdps[name].with_name(name + suffix) / "control.json") for suffix in ("", "768"))
        check(f"writes the same record at another precision ({name})", first == second, f"{first}\n{second}")
    check("writes a start measure", any(block["start_measure"] for block in
                                        record(sdps["measured"] / "control.json")["blocks"]))
    for name, sdp in sdps.items():
        blocks = record(sdp / "control.json")["blocks"] if name != "old" else []
        sizes = [json.loads((sdp / f"block_info_{i}.json").read_text()) for i in range(len(blocks))]
        check(f"records the sizes of the blocks ({name})",
              sizes == [{key: block[key] for key in ("dim", "num_points")} for block in blocks], sizes)
    labels = [block.get("label") for block in json.loads((sdps["labeled"] / "pmp_info.json").read_text())]
    check("keeps the labels in pmp_info.json", labels == ["first", "second", None, None], labels)
    check("has another scale of the block of degree 0 at the other point", scales["a"] != scales["b"], scales)
    reusing = tests.convert("reusing", {"": folder / "a.input/continuum.json", "point.json": point_b},
                            [*POINTS, "--reuseSdp", a, "--replaceInput", folder / "reusing.input/point.json"])
    check("writes the same record with --reuseSdp", record(reusing / "control.json")
          == record(sdps["b"] / "control.json"))
    legacy = folder / "legacy"
    shutil.copytree(a, legacy)
    edited(legacy / "control.json", lambda c: c.pop("normalization_hash"))
    accepted("from a state with the older SDP control file", legacy, binary)
    code, log = tests.run(1, tests.pmp2sdp, ["-p", 512, "--outputFormat", "json", *POINTS,
                          "-i", folder / "reusing.input/list.nsv", "-o", folder / "legacy_reuse",
                          "--reuseSdp", legacy, "--replaceInput", folder / "reusing.input/point.json"])
    check("refuses reuse without normalization_hash",
          code != 0 and "needs normalization_hash" in log and "write that SDP again" in log, log)
    neighbor = tests.convert("neighbor", program_b, [*POINTS, "--workingBasisFrom", sdps["framed"]])
    updated = tests.convert("updated", {"": folder / "framed.input/continuum.json", "point.json": point_b},
                            [*POINTS, "--reuseSdp", sdps["framed"], "--replaceInput",
                             folder / "updated.input/point.json"])
    check("writes the same record with --reuseSdp in a working basis", record(updated / "control.json")
          == record(neighbor / "control.json"))

    for name, original in [("extra_basis", a), ("missing_basis", sdps["framed"]),
                           ("empty_id", sdps["framed"]), ("wrong_settings", sdps["framed"])]:
        donor = folder / name
        shutil.copytree(original, donor)
        if name == "extra_basis":
            shutil.copytree(sdps["framed"] / "frame", donor / "frame")
        elif name == "missing_basis":
            (donor / "frame").rename(donor / "unused")
        elif name == "empty_id":
            edited(donor / "control.json", lambda c: c["problem"].update(frame=""))
        else:
            edited(donor / "control.json", lambda c: c["settings"].pop("working_basis_extra_precision"))
        _, code, log = tests.solve("solve_" + name, donor)
        check("solver refuses " + name, code != 0 and "working basis" in log.lower(), log)
        for option in ("--reuseSdp", "--workingBasisFrom"):
            inputs = folder / ("reusing.input" if original == a else "updated.input")
            extra = ["--replaceInput", inputs / "point.json"] if option == "--reuseSdp" else []
            code, log = tests.run(1, tests.pmp2sdp, ["-p", 512, "--outputFormat", "json", *POINTS,
                                  "-i", inputs / "list.nsv", "-o", folder / (name + option),
                                  option, donor, *extra])
            check(option + " refuses " + name, code != 0 and "working basis" in log.lower(), log)

    check_layouts(tests, "polynomial", a, "x,y,X,Y")
    check_layouts(tests, "sdpa", Path(__file__).resolve().parent / "data/SDPLIB/data/truss1.dat-s", "x,X,Y")

    # A matching checkpoint and one with a different normalization
    queue_binary_starts(tests, a, sdps["n"], binary)
    accepted("from a text state on another number of processes", a, text, processes=2)
    accepted("at a higher precision from a binary state", sdps["a768"], binary, precision=768)
    accepted("at a higher precision from a text state", sdps["a768"], text, precision=768)
    accepted("from a state with another scale of the block of degree 0", sdps["scaled"], states["few_digits"] / "ck",
             SCALED)
    accepted("the same from a text state on another number of processes", sdps["scaled"], states["few_digits"] / "out",
             SCALED, processes=2)
    # At the optimum x and X of this block are almost 0, and nothing would show their scale. So also from an earlier state
    stopped = "maxIterations exceeded"
    cut, code, log = tests.solve("cut", sdps["few_digits"], options=["--maxIterations=5"])
    check("stops after five iterations", code == 0 and stopped in log, log)
    loaded, code, log = tests.solve("loaded", sdps["scaled"], cut / "ck", options=["--maxIterations=0"])
    check("loads that state and stops", code == 0 and stopped in log, log)
    # The files of the block of degree 0, and the factor of their numbers
    factors = {"x_3.txt": Fraction(1, 128), "X_matrix_6.txt": Fraction(1, 128), "Y_matrix_6.txt": Fraction(128)}
    files = sorted(path.name for path in (cut / "out").glob("*.txt") if path.name[0] in "xXyY")
    check("writes the files of the block of degree 0", factors.keys() <= set(files), files)
    for file in files:
        before, after = (numbers(folder / "out", file) for folder in (cut, loaded))
        check(f"loads {file} at the SDP's scale", len(before) == len(after) and any(before) and all(
            abs(b * factors.get(file, 1) - a) <= abs(a) / 10**100 for b, a in zip(before, after)))
    accepted("at a neighboring point", sdps["b"], binary, SCALED, same_point=False)
    accepted("with a warning if a file has another name", sdps["renamed"], binary,
             "have other names than those of the SDP")
    refused("an SDP without a record", sdps["old"], binary, f"the SDP {NO_RECORD}")
    for kind in ("ck", "out"):
        accepted(f"without any record ({kind})", sdps["old"], states["old"] / kind, ONLY_SIZES)

    vectors, _, _ = tests.solve("vectors", a, written="x,y", options=["--maxIterations=1"])
    check("leaves no problem.json beside x and y alone", (vectors / "out/x_0.txt").exists()
          and not (vectors / "out/problem.json").exists())

    # Another run writes to the folder of a complete text state: only y, or it is stopped after some files, here since
    # the folder with the name of a file can't be written
    incomplete = "are not a complete state"
    for name, written in (("partial", "y"), ("stopped", "x,y,X,Y")):
        output = Path(shutil.copytree(text, folder / name / "out"))
        if name == "stopped":
            (output / "Y_matrix_4.txt").unlink()
            (output / "Y_matrix_4.txt").mkdir()
        _, code, log = tests.solve(name, sdps["b"], written=written)
        check(f"ends as expected ({name})", (code == 0) == (name == "partial"), log)
        if name == "stopped":
            (output / "Y_matrix_4.txt").rmdir()
            shutil.copy(text / "Y_matrix_4.txt", output)
        refused(f"the files of two states ({name})", a, output, incomplete)

    # Each entry of the state's record alone
    entries = (
        ("another number of blocks", lambda p: p["blocks"].pop(), "number of blocks: 3 in the state, 4 in the SDP"),
        ("another dimension", lambda p: p["blocks"][1].update(dim=9), "): dimension: 9 in the state, 1 in the SDP"),
        ("another number of points", lambda p: p["blocks"][0].update(num_points=9), "number of points: 9 in the state"),
        ("another rule for the points", lambda p: p.update(points="file 01"),
         "rule for the points: file 01 in the state, poleQuadrature in the SDP"),
        ("another working basis", lambda p: p.update(frame="01"), "working basis: 01 in the state, none in the SDP"),
        ("another component left out", lambda p: p.update(eliminated=2),
         "component that the normalization leaves out of y: 2 in the state, 0 in the SDP"),
        ("another start measure", lambda p: p["blocks"][2].update(start_measure="01"),
         "): start measure: 01 in the state, none in the SDP"),
        ("a record of another version", lambda p: p.update(version=3), "The record of the problem has another version"),
    )
    for original, file in ((binary, "checkpoint.json"), (text, "problem.json")):
        for i, (what, change, message) in enumerate(entries):
            state = Path(shutil.copytree(original, folder / f"{file}.{i}"))
            edited(state / file, lambda content, change=change: change(content["problem"]))
            refused(f"{what} ({file})", a, state, message)
        state = Path(shutil.copytree(original, folder / f"{file}.old"))
        if original == binary:
            edited(state / file, lambda content: content.pop("problem"))
        else:
            (state / file).unlink()
        refused(f"a state without a record ({file})", a, state, f"the state {NO_RECORD}")

    nearby_objectives(tests, sdps, states)

    # The same by the converter
    refused("a state at other points", sdps["sample_points"], binary,
            "rule for the points: poleQuadrature in the state, samplePoints in the SDP")
    refused("swapped files", sdps["swapped"], states["halves"] / "ck",
            "order of the blocks: block 0: matrix 0 of half0.json in the state, matrix 0 of half1.json in the SDP")
    refused("swapped matrices with labels", sdps["swapped_labeled"], states["labeled"] / "ck",
            "label of block 0: first in the state, second in the SDP")
    accepted("matrices with the same label", sdps["same_label"], states["same_label"] / "ck")
    refused("swapped matrices with the same label", sdps["swapped_same_label"], states["same_label"] / "ck",
            "order of the blocks: block 0: sector, matrix 0 of half0.json in the state, "
            "sector, matrix 0 of half1.json in the SDP")
    spectrum = folder / "spectrum.json"
    code, log = tests.run(1, Path(tests.sdpb).with_name("spectrum"), [
        "-i", sdps["same_label"] / "pmp_info.json", "--solution", states["same_label"] / "out", "-o", spectrum,
        "--precision=512", "--threshold=1e-10"])
    check("writes the spectrum of matrices with the same label",
          code == 0 and len(json.loads(spectrum.read_text())) == 4, log)

    # If exporting the original basis fails, the working checkpoint must
    # still recover the optimum without another step.
    home = folder / "blocked/ck/home"
    home.parent.mkdir(parents=True)
    home.write_text("not a directory")
    blocked, code, log = tests.solve("blocked", sdps["framed"])
    check("reports a failed export without publishing an answer",
          code != 0 and "Publishing the checkpoint in the original basis" in log
          and not any((blocked / "out" / name).exists() for name in ("out.txt", "out.json")), log)
    home.unlink()
    _, code, log = tests.solve("blocked", sdps["framed"], options=["--maxIterations=0"])
    check("recovers the optimum after a failed export",
          code == 0 and "Loading binary checkpoint" in log and OPTIMUM in log, log)
    accepted("in the original basis after retrying the export", a, home)

    header = {"objective": ["0", "1"], "normalization": ["1", "0.5"]}
    block = {MATRICES: [{"polynomials": [[[["2", "2"], ["1", "1"]]]]}]}
    donor = tests.convert("cancellation", {"header.json": header, "block.json": block}, POINTS)
    inputs = folder / "cancellation.input"
    reuse = ["-p", 512, "--outputFormat", "json", *POINTS, "-i", inputs / "list.nsv",
             "--reuseSdp", donor, "--replaceInput", inputs / "header.json"]
    code, log = tests.run(1, tests.pmp2sdp, [*reuse, "-o", folder / "unchanged"])
    check("accepts unchanged normalization", code == 0, log)
    header["normalization"][1] += "0" * 198 + "1"
    (inputs / "header.json").write_text(json.dumps(header))
    code, log = tests.run(1, tests.pmp2sdp, [*reuse, "-o", folder / "changed"])
    check("refuses normalization changed below output precision",
          code != 0 and "normalization differs at conversion precision" in log, log)

    # A missing normalization is implicit in the frame computation only.
    implicit = {"scalar.json": {"objective": ["0", "1"], MATRICES: [
        {"polynomials": [[[["4", "1"], ["-1"]]]]}, {"polynomials": [[[["1"], ["1"]]]]}]}}
    plain = tests.convert("implicit_plain", implicit)
    basis = tests.convert("implicit_basis", implicit, ["--workingBasisPrecision", "512"])
    state = tests.solved("implicit_state", basis)
    accepted("from home with omitted normalization", plain, state / "ck/home")
    for option in ("--workingBasisFrom", "--reuseSdp"):
        source = folder / "implicit_basis.input/scalar.json"
        extra = ["--replaceInput", source] if option == "--reuseSdp" else []
        code, log = tests.run(1, tests.pmp2sdp, ["-p", 512, "-i", source, "-o", basis / "frame", option, basis, *extra])
        check("protects the donor of " + option,
              code != 0 and "part of the donor" in log and (basis / "frame/basis.txt").is_file(), log)

    basis_file = basis / "frame/basis.txt"
    changed_basis, count = re.subn(r"p(-?\d+)$", lambda m: "p" + str(int(m[1]) + 1), basis_file.read_text())
    assert count == 1
    basis_file.write_text(changed_basis)
    _, code, log = tests.solve("wrong_basis", basis)
    check("refuses a doubled coefficient in the basis", code != 0 and "Wrong working basis" in log, log)
    code, log = tests.run(1, tests.pmp2sdp, ["-p", 512, "-i", source, "-o", folder / "copied",
                                          "--workingBasisFrom", basis])
    check("refuses to copy a different basis", code != 0 and "Wrong working basis" in log, log)

    # Working bases
    framed = states["framed"]
    accepted("in the same working basis", sdps["framed"], framed / "ck")
    accepted("in the same working basis from a text state", sdps["framed"], framed / "out")
    accepted("in the same working basis at a neighboring point", neighbor, framed / "ck", same_point=False)
    accepted("in the same working basis at a neighboring point, written with --reuseSdp", updated, framed / "ck", same_point=False)
    accepted("in a working basis that was made again at a higher precision", sdps["framed768"], framed / "ck", precision=768)
    accepted("in the original basis from home/", a, framed / "ck/home")
    refused("a state in a working basis", a, framed / "ck", "none in the SDP. The checkpoint of a run in a working basis")
    refused("a text state in a working basis", a, framed / "out", "working basis: ")
    refused("a state in the original basis", sdps["framed"], binary, "working basis: none in the state")
    unmeasured = Path(shutil.copytree(sdps["measured"], folder / "unmeasured"))
    edited(unmeasured / "control.json",
           lambda control: [block.update(start_measure="") for block in control["problem"]["blocks"]])
    refused("a state with another start measure", unmeasured, states["measured"] / "ck", "): start measure: ")
    return tests.finish()


if __name__ == "__main__":
    if not __debug__:
        sys.exit("run the tests with Python assertions enabled (unset PYTHONOPTIMIZE and omit -O)")
    options = sys.argv[1:]
    part = options.pop(0) if options and options[0] in ("--quick", "--approx-objective") else None
    launcher = "mpirun --oversubscribe --bind-to none"
    if options and options[0].startswith("--mpirun="):
        launcher = options.pop(0)[len("--mpirun="):]
    if len(options) != 2 or options[0].startswith("-"):
        sys.exit(__doc__)
    programs = [str(Path(option).resolve()) for option in options]
    with tempfile.TemporaryDirectory(prefix="state_record.") as temporary, ThreadPoolExecutor(
            max(1, len(os.sched_getaffinity(0)) // 2) if hasattr(os, "sched_getaffinity") else 1) as threads:
        sys.exit(main(launcher, *programs, Path(temporary), pool=threads, part=part))

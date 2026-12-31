"""Zechuan Zheng's interval problems. Convert the PMP, then check both objectives
against extrema obtained by differentiation, independently of the SDP. Then the same
programs at encoding points and in a working basis, and questions of feasibility there."""

import argparse
import json
import os
import re
import tempfile
from decimal import Decimal, localcontext
from pathlib import Path

from problems import DUAL_FEASIBLE, PRIMAL_FEASIBLE
from run import CAN_CHOOSE_CORES, CORES, OBJECTIVE_ERROR, OPTIMAL, Sdpb, Too_Slow, run_on, solve, what_went_wrong


def cases():
    with localcontext() as context:
        context.prec = 80
        # Maximize -z with P + z Q >= 0, i.e. minimize P/Q where Q > 0.
        # Even: the positive minimum has x^2 = (1 + sqrt(145))/12.
        even = [["1", "0", "0", "0", "1"], ["0", "0", "1", "0", str(Decimal(1) / 12)]]
        square = (1 + Decimal(145).sqrt()) / 12
        minimum = (1 + square**2) / (square + square**2 / 12)
        yield "half-line control", {"polynomials": [[even]]}, minimum
        for ends, answer in [
            (["0.5", "2"], minimum),
            (["0", "0.5"], Decimal(204) / 49),
            (["2", "3"], Decimal(51) / 16),
            (["-2", "-1"], minimum),
            (["-0.5", "0.5"], Decimal(204) / 49),
        ]:
            yield f"even {ends}", {"domain": {"interval": ends}, "polynomials": [[even]]}, answer
        # Odd: x = 2^(-1/3) at the interior minimum.
        odd = [["1", "0", "0", "1"], ["0", "1"]]
        for ends, answer in [
            (["0.5", "1"], Decimal("1.5") * Decimal(2) ** (Decimal(1) / 3)),
            (["1", "2"], Decimal(2)),
            (["0.25", "0.5"], Decimal("2.25")),
        ]:
            yield f"odd {ends}", {"domain": {"interval": ends}, "polynomials": [[odd]]}, answer

        # T_2(x-2) attains -1 inside [1,3]. Sampling the same polynomial
        # at both endpoints and its minimum gives a second representation.
        domain = {"interval": ["1", "3"], "polynomialBasis": "chebyshev"}
        yield "Chebyshev", {"domain": domain, "polynomials": [[[["2", "0", "1"], ["1"]]]]}, Decimal(1)
        yield "values", {"domain": domain, "samplePoints": ["1", "2", "3"],
                         "sampledValues": [[[["3", "1", "3"], ["1", "1", "1"]]]]}, Decimal(1)


def invalid():
    block = {"domain": {"interval": ["0", "1"]}, "polynomials": [[[["1", "0", "1"], ["1"]]]]}
    yield "reversed", dict(block, domain={"interval": ["1", "0"]}), "requires a < b"
    yield "point", dict(block, domain={"interval": ["1", "1"]}), "requires a < b"
    yield "pole", dict(block, prefactor={"constant": "1", "base": "1", "poles": ["0.25"]}), "Prefactor pole"
    yield "degree", dict(block, bilinearBasis=[["1"], ["0", "0", "1"]]), "must have degree"
    yield "repeated point", dict(block, samplePoints=["0", "0", "1"]), "must be distinct"
    yield "unequal scales", dict(block, sampleScalings=["1"] * 3, reducedSampleScalings=["2"] * 3), "must equal"


def programs():
    for name, block, expected in [*cases(), *invalid()]:
        yield name, {"objective": ["0", "-1"], "normalization": ["1", "0"],
                     "PositiveMatrixWithPrefactorArray": [block]}, expected

    # Maximize -z-w. On [1,2], 3-x+z >= 0 gives -z <= 1 at x=2.
    # On the half-line, 2+x+w >= 0 gives -w <= 2 at x=0. If the domain
    # leaked from the first block to the second, the optimum would change.
    window = {"domain": {"interval": ["1", "2"], "polynomialBasis": "chebyshev"},
              "polynomials": [[[["1.5", "-0.5"], ["1"], ["0"]]]]}
    half_line = {"polynomials": [[[["2", "1"], ["0"], ["1"]]]]}
    yield "mixed with half-line", {"objective": ["0", "-1", "-1"], "normalization": ["1", "0", "0"],
                                   "PositiveMatrixWithPrefactorArray": [window, half_line]}, Decimal(3)


ENCODINGS = {
    "": [],
    ", at encoding points": ["--encodingPoints", "poleQuadrature"],
    ", in a working basis": ["--encodingPoints", "poleQuadrature", "--workingBasisPrecision", 384],
}


def questions():
    """Is there a z with P + z Q >= 0 on the interval and z <= c, the latter from c + x - z >= 0 on the half-line? There is if
    c > -(minimum of P/Q on the interval). P and Q are the even polynomials of cases(), whose minimum on the half-line is 1.84,
    so that a block that lost its interval or its weights would change the first answer."""
    even = [["1", "0", "0", "0", "1"], ["0", "0", "1", "0", str(Decimal(1) / 12)]]
    # The default scalings make all rows equal, and then the start measure leaves them as they are. The bases have the right
    # degrees, and are not orthonormal
    given = {"sampleScalings": ["1", "20", "300", "7", "0.5"],
             "bilinearBasis_0": [["1"], ["3", "1"], ["1", "0", "5"]], "bilinearBasis_1": [["2"], ["1", "7"]]}
    for ends, c, feasible, more in [(["2", "3"], "-3", True, given), (["2", "3"], "-3.3", False, {}),
                                    (["-0.5", "0.5"], "-4", True, {}), (["-0.5", "0.5"], "-4.2", False, given)]:
        window = {"domain": {"interval": ends}, "polynomials": [[even]], **more}
        half_line = {"polynomials": [[[[c, "1"], ["-1"]]]]}
        yield (f"even {ends}, z <= {c}" + ", scalings and bases given" * bool(more),
               {"objective": ["0", "0"], "normalization": ["1", "0"],
                "PositiveMatrixWithPrefactorArray": [window, half_line]}, feasible)


class Failed(Exception):
    pass


class Refused(Failed):
    def __init__(self, code, text):
        super().__init__(f"pmp2sdp exit {code}: {what_went_wrong(text)}")
        self.text = text


class Folder:
    def __init__(self, build, path, mpirun):
        self.converter = Sdpb(build / "pmp2sdp", mpirun)
        self.solver = Sdpb(build / "sdpb", mpirun)
        self.path = path
        self.cores = [next(iter(CORES))]

    def convert(self, program, sdp, *options, precision=512):
        """What pmp2sdp printed. program: one, or the name of its file"""
        pmp = program
        if isinstance(program, dict):
            pmp = f"{sdp}.json"
            (self.path / pmp).write_text(json.dumps(program))
        command = self.converter.command(1)
        command += ["-p", precision, "-i", self.path / pmp, "-o", self.path / sdp, *options]
        text, code = run_on(self.cores, list(map(str, command)))
        if code:
            raise Refused(code, text)
        return text

    def solve(self, sdp, out, end, **options):
        code, text, fields = solve(self.solver, self.cores, self.path / sdp, self.path / out, {"precision": 512, **options}, 1)
        if code or fields.get("terminateReason") != end:
            raise Failed(f"sdpb exit {code}, {fields.get('terminateReason')} and not {end}: {what_went_wrong(text)}")
        return text, fields

    def same_blocks(self, *sdps):
        files = [{path.name: path.read_bytes() for path in (self.path / sdp).glob("block_*")} for sdp in sdps]
        if not files[0] or files[0] != files[1]:
            raise Failed(f"the blocks of {' and '.join(sdps)} differ")


def check_optimum(folder, program, expected, options):
    if isinstance(expected, str):
        try:
            folder.convert(program, "sdp", *options)
        except Refused as error:
            if expected in error.text:
                return
            raise Failed(f"expected refusal '{expected}': {error}") from None
        raise Failed(f"expected refusal '{expected}'")
    folder.convert(program, "sdp", *options)
    _, fields = folder.solve("sdp", "out", OPTIMAL)
    for key in ("primalObjective", "dualObjective"):
        if key not in fields or abs(Decimal(fields[key]) - expected) > OBJECTIVE_ERROR:
            raise Failed(f"{key} = {fields.get(key)}, expected {expected}")


def changed_blocks(folder, sdp):
    """The blocks whose weights were changed for the start"""
    info = json.loads((folder.path / sdp / "pmp_info.json").read_text())
    return [int(block["index"]) for block in info if "startMeasureFactors" in block]


def check_question(folder, program, feasible):
    """The answer in a working basis. And the states that a solve leaves in the original basis have to be feasible, with the
    same objective, in the SDP that has neither the basis nor the changed weights"""
    folder.convert(program, "sdp", *ENCODINGS[", in a working basis"])
    folder.convert("sdp.json", "plain", *ENCODINGS[", at encoding points"])
    given = "sampleScalings" in program["PositiveMatrixWithPrefactorArray"][0]
    if changed_blocks(folder, "sdp") != ([0, 1] if given else [1]):
        raise Failed(f"the weights of blocks {changed_blocks(folder, 'sdp')} have changed")

    for wanted, end in [("findPrimalFeasible", PRIMAL_FEASIBLE)] + [("findDualFeasible", DUAL_FEASIBLE)] * feasible:
        _, before = folder.solve("sdp", wanted, end, noFinalCheckpoint=False, **{wanted: None})
        _, after = folder.solve("plain", wanted + "-again", end, initialCheckpointDir=folder.path / f"{wanted}.ck/home", **{wanted: None})
        objectives = [Decimal(fields["primalObjective"]) for fields in (before, after)]
        # A step would change it in its first digits. Beside a primal error it isn't the same number in both bases
        if abs(objectives[1] / objectives[0] - 1) > Decimal("1e-10"):
            raise Failed("the state in home/ has the objective {1}, and had {0}".format(*objectives))
    if not feasible:
        # A point x, X > 0 with a negative objective proves that there is no z. It grows without end
        _, fields = folder.solve("sdp", "out", "maxComplementarity exceeded", findDualFeasible=None)
        if not Decimal(fields["primalError"]) < Decimal("-1e-10") * Decimal(fields["primalObjective"]):
            raise Failed(f"no proof: primalObjective = {fields['primalObjective']}, primalError = {fields['primalError']}")


def check_updates(folder):
    """An interval around zero, whose middle point is a rounding error, in one file, and a block of the half-line in another"""
    program = next(program for name, program, _ in questions() if "-0.5" in name and "given" in name)
    window, half_line = program["PositiveMatrixWithPrefactorArray"]
    other = {"polynomials": [[[["-4.05", "1"], ["-1"]]]]}
    for name, part in [("window", {**program, "PositiveMatrixWithPrefactorArray": [window]}),
                       ("point", {"PositiveMatrixWithPrefactorArray": [half_line]}),
                       ("other", {"PositiveMatrixWithPrefactorArray": [other]})]:
        (folder.path / f"{name}.json").write_text(json.dumps(part))
    (folder.path / "old.nsv").write_bytes(b"window.json\0point.json\0")
    (folder.path / "new.nsv").write_bytes(b"window.json\0other.json\0")
    points = ENCODINGS[", at encoding points"]
    for name, options in [("points", points), ("basis", ENCODINGS[", in a working basis"])]:
        old, full, reused = (f"{name}-{kind}" for kind in ("old", "full", "reused"))
        folder.convert("old.nsv", old, *options)
        given = ["--workingBasisFrom", folder.path / old] if name == "basis" else []
        folder.convert("new.nsv", full, *points, *given)
        folder.convert("new.nsv", reused, *points, "--reuseSdp", folder.path / old, "--replaceInput", folder.path / "other.json")
        folder.same_blocks(full, reused)
    # Only the half-line block loses digits. Link it and recompute the interval.
    text = folder.convert("old.nsv", "reuse-point", *points, "--reuseSdp", folder.path / "basis-old",
                          "--replaceInput", folder.path / "window.json")
    loss = json.loads((folder.path / "basis-old/frame/frame.json").read_text())["digits_lost"]
    # The block estimate is the first loss, before the one for the objective.
    reported = re.search(r"^Working basis:[^\n]*?\s(\S+) decimal digits\b", text, re.M)
    if not loss or not reported or reported[1] != str(loss):
        raise Failed("the printed cancellation omits a reused block: " + what_went_wrong(text))
    folder.convert("old.nsv", "same", *points, "--workingBasisFrom", folder.path / "basis-old")
    folder.same_blocks("basis-old", "same")
    text = folder.convert("old.nsv", "coarser", *points, "--workingBasisFrom", folder.path / "basis-old", precision=192)
    if "; 0 blocks have other encoding points" not in text or changed_blocks(folder, "coarser") != [0, 1]:
        raise Failed("at another precision a block doesn't take the scalings: " + what_went_wrong(text))


def check_constant_objective(folder):
    """The normalization fixes the objective to 1/3. A small perturbation makes it nonconstant."""
    program = next(questions())[1]
    program["normalization"] = ["3", "6"]
    for constant in (True, False):
        program["objective"] = ["1", "2" if constant else "2." + "0" * 89 + "1"]
        for encoding, options in ENCODINGS.items():
            folder.convert(program, "sdp", *options)
            data = json.loads((folder.path / "sdp/objectives.json").read_text())
            b, = data["b"]
            if (Decimal(b) == 0) != constant:
                raise Failed(f"constant={constant}{encoding}, got b={b}")
            if constant and abs(3 * Decimal(data["constant"]) - 1) > Decimal("1e-25"):
                raise Failed(f"wrong constant{encoding}: {data['constant']}")


def check_neighbour(folder, change):
    """A state starts the solver at a neighbouring point, in the same basis and with the same weights. The default scalings of the
    interval block are others there"""
    program = next(program for name, program, feasible in questions() if feasible and "given" not in name)
    changed = json.loads(json.dumps(program))
    for block in changed["PositiveMatrixWithPrefactorArray"]:
        if "domain" in block:
            block["polynomials"][0][0][0][0] = change
    points = ENCODINGS[", at encoding points"]
    for sdp in ("old", "new"):
        (folder.path / sdp).mkdir()
    folder.convert(program, "old/pmp", *ENCODINGS[", in a working basis"])
    folder.convert(changed, "new/pmp", *points, "--workingBasisFrom", folder.path / "old/pmp")
    options = {"findDualFeasible": None}
    folder.solve("old/pmp", "out", DUAL_FEASIBLE, noFinalCheckpoint=False, **options)
    folder.solve("new/pmp", "again", DUAL_FEASIBLE, initialCheckpointDir=folder.path / "out.ck", **options)


def check_sample_cancellation(folder):
    """A large unscaled sample can hide all the loss at the other endpoint."""
    def interval(values, scales):
        return {"domain": {"interval": ["0", "1"]}, "samplePoints": ["0", "1"],
                "sampleScalings": scales, "sampledValues": [[values]]}

    def require_loss(pmp, name, bits, *options, message="the change of basis"):
        try:
            folder.convert(pmp, name, "--pmpPrecision", bits, *options, precision=384)
        except Refused as error:
            if message not in error.text or "the change of basis" not in error.text:
                raise
        else:
            raise Failed(f"{name} missed cancellation in a sampled block")

    # Two equally weighted output entries after twenty bits cancel at zero.
    cold = {"objective": ["0", "1"], "normalization": ["1", "1"],
            "PositiveMatrixWithPrefactorArray": [
                interval([["1", "0"], [near, right]], ["1048576", "1"])
                for near, right in [("0.99999904632568359375", "1"), ("1.00000095367431640625", "1048576")]]}
    require_loss(cold, "cold-loss", 386, "--workingBasisPrecision", 512)
    # The second component of the normalization cancels exactly in
    # this basis. Isolate the finite loss with a different normalization.
    require_loss(cold, "cold-zero", 406, "--workingBasisPrecision", 512,
                 message="convert without a working basis")
    folder.convert(cold, "original", "--pmpPrecision", 406, precision=384)
    cold["normalization"] = ["1", "0"]
    require_loss(cold, "cold-boundary", 405, "--workingBasisPrecision", 512)
    folder.convert(cold, "cold", "--pmpPrecision", 406, "--workingBasisPrecision", 512, precision=384)

    # Supply the basis directly. Making it from the inverse triangular
    # matrix would introduce genuine cancellations in the donor itself.
    frame = folder.path / "given/frame"
    frame.mkdir(parents=True)
    (frame / "DONE").write_text("\n")
    (frame / "frame.json").write_text('{"Q_precision":384}')
    (frame / "basis.txt").write_text(
        "functional_basis 2\n5 0\n0 1 0 1p0\n1 1 1 1p0\n2 1 2 1p0\n3 1 3 1p0\n4 4 1 1p0 2 1p0 3 1p0 4 1p0\n")
    pmp = {"objective": ["0", "0", "0", "0", "-1"], "normalization": ["1", "0", "0", "0", "0"]}
    basis = ["--workingBasisFrom", folder.path / "given", "--outputFormat", "json"]

    def problem(bits, last):
        large = str(2**bits)
        weight = f"{5**bits}e-{bits}"
        samples = [["-1", "-1"], [large, large], ["1", "1"], ["-" + large, "0"], last]
        return {**pmp, "PositiveMatrixWithPrefactorArray": [interval(samples, ["1", weight])]}

    # M + 1 - M (+ 1), M = 2^1536, can round to zero (or one).
    for name, last, answer in [("unit", [], -1), ("two", ["1", "1"], -2)]:
        current = problem(1536, last)
        require_loss(current, name + "-loss", 768, *basis, "--workingBasisExtraPrecision", 384)
        folder.convert(current, name, *basis, "--workingBasisExtraPrecision", 2048,
                       "--pmpPrecision", 2432, precision=384)
        block = json.loads((folder.path / name / "block_data_0.json").read_text())
        if Decimal(block["B"][0][-1]) != answer:
            raise Failed(f"{name} wrote the wrong left endpoint")

    # A true zero at one endpoint with a well determined weighted maximum.
    require_loss(problem(1, ["-1", "1"]), "zero", 768, *basis)

    # A change of grid can reverse the order of the two samples.
    swapped = problem(1536, ["1", "1"])
    block = swapped["PositiveMatrixWithPrefactorArray"][0]
    del block["domain"]
    block["prefactor"] = {"base": "0.5", "constant": "1", "poles": []}
    grid = [{"samplePoints": ["1", "0"], "sampleScalings": block["sampleScalings"][::-1]}]
    block["sampleScalings"] = ["1", "1"]
    path = folder.path / "grid.json"
    path.write_text(json.dumps(grid))
    require_loss(swapped, "reversed", 768, *basis, "--workingBasisExtraPrecision", 384,
                 "--encodingPoints", "file", "--encodingPointsFile", path)

    # A zero from rounded products and an exact zero are indistinguishable.
    block["sampledValues"][0][0][-1] = []
    grid_options = [*basis, "--workingBasisExtraPrecision", 384,
                    "--encodingPoints", "file", "--encodingPointsFile", path]
    require_loss(swapped, "rounded-zero", 768, *grid_options)
    block["sampledValues"][0][0][2] = []
    require_loss(swapped, "true-zero", 768, *grid_options)

    # Weighting the points cannot resolve this ambiguity either.
    del block["prefactor"]
    block["domain"] = {"interval": ["0", "1"]}
    block["sampledValues"][0][0][1][1] = "1"
    require_loss(swapped, "weighted-zero", 768, *basis)
    # The same stored data could also come from a nonzero result.
    block["sampledValues"][0][0][1][0] = str(2**1536 + 2)
    require_loss(swapped, "rounded-input", 768, *basis)

    # The polynomial 2 + M x / 2. Its largest coefficient hides the
    # loss at zero. No component vanishes at the other end.
    coefficients = problem(1536, ["1", "1"])
    block = coefficients["PositiveMatrixWithPrefactorArray"][0]
    large = str(2**1536)
    del block["sampledValues"]
    block["polynomials"] = [[[["-1"], [large], ["1"], ["-" + large, str(2**1535)], ["1"]]]]
    require_loss(coefficients, "coefficient-loss", 768, *basis, "--workingBasisExtraPrecision", 384)
    folder.convert(coefficients, "coefficients", *basis, "--workingBasisExtraPrecision", 2048,
                   "--pmpPrecision", 2432, precision=384)
    data = json.loads((folder.path / "coefficients/block_data_0.json").read_text())
    if Decimal(data["B"][0][-1]) != -2:
        raise Failed("wrong constant term after changing basis")

    # The last sum is 2 at x = 1. Adding coefficients first can give
    # 1 even though the large constant term looks well determined.
    m, t = 2**1024, 2**704
    terms = [[-1], [m, -m], [1], [-m, m], [t + 1, -t]]
    block["polynomials"] = [[[list(map(str, poly)) for poly in terms]]]
    require_loss(coefficients, "linear", 768, *basis)
    # Keep each summand nonzero at both ends to check the boundary
    # independently of the refusal of exact zeros.
    terms[1][0] += 1
    terms[3][0] -= 1
    block["polynomials"] = [[[list(map(str, poly)) for poly in terms]]]
    block["sampleScalings"] = ["1", "1"]
    require_loss(coefficients, "linear-near", 768, *basis)
    folder.convert(coefficients, "linear-more", *basis, "--workingBasisExtraPrecision", 2048,
                   "--pmpPrecision", 2432, precision=384)
    data = json.loads((folder.path / "linear-more/block_data_0.json").read_text())
    if Decimal(data["B"][1][-1]) != -2:
        raise Failed("wrong linear polynomial at the right endpoint")


def all_checks():
    yield "sample cancellation", check_sample_cancellation
    for name, program, expected in programs():
        for encoding, options in ENCODINGS.items():
            if not encoding or name in ("even ['-2', '-1']", "odd ['0.25', '0.5']", "Chebyshev", "values", "mixed with half-line"):
                yield name + encoding, lambda folder: check_optimum(folder, program, expected, options)
    for name, program, feasible in questions():
        yield name, lambda folder: check_question(folder, program, feasible)
    yield "updates", check_updates
    yield "constant objective", check_constant_objective
    for change in ("1.01", "1." + "0" * 17 + "1"):
        yield f"state of a neighbour, 1 -> {change}", lambda folder: check_neighbour(folder, change)


def checks(build, only=(), mpirun=Sdpb.mpirun):
    for name, check in all_checks():
        if only and name not in only:
            continue
        with tempfile.TemporaryDirectory() as path:
            faults = []
            try:
                check(Folder(build, Path(path), mpirun))
            except (Failed, Too_Slow) as error:
                faults = [str(error)]
            finally:
                if CAN_CHOOSE_CORES:
                    os.sched_setaffinity(0, CORES)
            yield f"interval, {name}", faults, ""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="directory containing pmp2sdp and sdpb")
    parser.add_argument("--mpirun", default=Sdpb.mpirun)
    args = parser.parse_args()
    failed = False
    for name, faults, _ in checks(args.build.resolve(strict=True), mpirun=args.mpirun):
        print(name, *(faults or ["ok"]), flush=True)
        failed |= bool(faults)
    raise SystemExit(failed)

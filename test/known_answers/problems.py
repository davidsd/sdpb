"""The problems of run.py. Each aims at one thing that the real problems don't show."""

import json
import re
from dataclasses import dataclass, field
from decimal import Decimal
from typing import Callable, Optional

from known_answer import Problem

OPTIMAL = "found primal-dual optimal solution"
# Half the steps of the default start, 1e20
NEAR_START = {"initialMatrixScalePrimal": "1e3", "initialMatrixScaleDual": "1e3"}
PRIMAL_JUMP, DUAL_JUMP = "primal feasible jump detected", "dual feasible jump detected"
PRIMAL_FEASIBLE, DUAL_FEASIBLE = "found primal feasible solution", "found dual feasible solution"
MAX_COMPLEMENTARITY = "maxComplementarity exceeded"
PRIMAL_STEP, DUAL_STEP = "primal step too small", "dual step too small"
# The ends that claim a point of one side
CLAIMS = {"primal": (OPTIMAL, PRIMAL_JUMP, PRIMAL_FEASIBLE), "dual": (OPTIMAL, DUAL_JUMP, DUAL_FEASIBLE)}
# The end of a problem without such a point: any reason that doesn't claim one
NO_PRIMAL_POINT, NO_DUAL_POINT = "no primal point", "no dual point"
# The end of a solve that can't reach the optimum: any reason. If it claims something, that has to be true
NOTHING_FALSE = "nothing false"
MAX_ITERATIONS, MAX_RUNTIME = "maxIterations exceeded", "maxRuntime exceeded"
# Every regular end, with exit code 0
REGULAR_ENDS = (
    *(OPTIMAL, PRIMAL_JUMP, DUAL_JUMP, PRIMAL_FEASIBLE, DUAL_FEASIBLE, MAX_ITERATIONS, MAX_RUNTIME),
    *(MAX_COMPLEMENTARITY, PRIMAL_STEP, DUAL_STEP),
)


@dataclass
class Case:
    name: str
    make: Callable[[], Problem]
    # The right reason to stop, or NO_PRIMAL_POINT, NO_DUAL_POINT or NOTHING_FALSE
    end: str = OPTIMAL
    options: dict = field(default_factory=dict)
    processes: tuple = (1,)
    # A state to start from: y, and x, X, Y of each 1x1 block
    start: tuple = ()


THREE_BLOCKS = [(1, 12, 3), (2, 6, 2), (1, 1, 0)]


def three_blocks():
    return Problem(40, THREE_BLOCKS, 12)


def shapes():
    """Small and odd sizes, and blocks of very different size"""
    one, large = (1, 1, 0), (1, 24, 4)
    # name: seed, blocks (dim, points, rank of X), variables
    for name, shape in {
        "one row beside large blocks": (1, [one, large, (2, 10, 2)], 20),
        "forty 1x1 matrices and a large one": (3, [one] * 40 + [(1, 30, 5)], 50),
        "1x1 and 4x4 matrices": (4, [one] * 10 + [(4, 6, 2)], 30),
        "matrices of one point": (5, [(3, 1, 0), (5, 1, 0), one, (1, 4, 1)], 12),
        "one block, 10 rows": (10, [(1, 10, 2)], 5),
        "one block, 11 rows": (11, [(1, 11, 2)], 5),
        "one block, 25 rows": (25, [(1, 25, 6)], 12),
        "one block, 25 polynomials": (49, [(1, 49, 12)], 24),
        "one variable": (8, [large, one], 1),
        "rows - 1 variables": (7, [(1, 8, 2), (2, 5, 1)], 22),
        "65 rows and 65 variables": (65, [(1, 40, 8), (2, 12, 3)], 65),
        "two stacks of small blocks": (9, [(1, 9, 2)] * 30 + [(1, 32, 5), (1, 33, 5)], 20),
    }.items():
        yield Case(name, lambda shape=shape: Problem(*shape), OPTIMAL, NEAR_START, (1, 3))


def zeros():
    """name: seed, blocks, variables, the row where column n begins in block j (None: zero there)"""
    for name, pattern in {
        "a column for every first row": (20, [(1, 30, 5)], 28, lambda j, n: n - 1),
        "each column in one block": (22, [(1, 12, 3)] * 4, 40, lambda j, n: n // 4 if n % 4 == j else None),
        "columns that begin in the last row": (25, [(1, 9, 2)] * 5, 30, lambda j, n: 8 if (n + j) % 3 else 0),
        "a band": (27, [(1, 6, 1)] * 20, 75, lambda j, n: n % 3 if 0 <= n // 4 - j < 3 else None),
    }.items():
        yield Case(name, lambda pattern=pattern: Problem(*pattern), OPTIMAL, NEAR_START, (1, 3))


def units():
    """Decades between the units of one kind. The optimum doesn't change"""
    for kind, spread in (("columns", 300), ("points", 45), ("points", 300), ("basis", 20), ("matrix", 20)):
        yield Case(f"{kind} over {spread} decades", lambda k=kind, s=spread: three_blocks().change_units(41, **{k: s}))
    # Minimize 2 x_1 - x_2 + x_3 at x_1 - x_2 = 1, x_3 = 1, x >= 0, where the solver sees x_2 in far smaller units
    rows = [(2, 1, 0), (-1, -1, 0), (1, 0, 1)]
    for exponent in (-60, -80):
        problem = lambda e=exponent: Problem.of_scalars(rows, [1, 1], 3, [0, e // 2, 0])
        yield Case(f"one constraint in units of 1e{exponent}", problem, OPTIMAL, {"precision": 512})
    loose = {name: "1e-10" for name in ("dualityGapThreshold", "primalErrorThreshold", "dualErrorThreshold")}
    start = {name: 1 for name in ("initialMatrixScalePrimal", "initialMatrixScaleDual")}
    problem = lambda: Problem.of_scalars(rows, [1, 1], 3, [0, -8, 0])
    yield Case("one constraint in units of 1e-16, below the thresholds", problem, OPTIMAL, {"precision": 512, **loose, **start})


def questions():
    """Problems that are feasible, or not, by a small margin. Error thresholds that can't be met leave the end to the jump"""

    def jump(side):
        return {"primalErrorThreshold": "1e-200", "dualErrorThreshold": "1e-200", f"detect{side}FeasibleJump": None}

    for margin in ("1e-8", "1e-35"):
        for name, make, end, side in (
            ("dual feasible", lambda m=margin: three_blocks().dual_question("-" + m), DUAL_JUMP, "Dual"),
            ("dual infeasible", lambda m=margin: three_blocks().dual_question(m), NO_DUAL_POINT, "Dual"),
            ("primal feasible", lambda m=margin: three_blocks().primal_question(m), PRIMAL_JUMP, "Primal"),
            ("primal infeasible", lambda m=margin: three_blocks().primal_question("-" + m), NO_PRIMAL_POINT, "Primal"),
        ):
            yield Case(f"{name} by {margin}", make, end, jump(side))
    # The first step, from 1e20 to 3e19, is on the cutoff: stepLengthReduction is 0.7. It is full only if it ends strictly
    # inside; otherwise it is a hair shorter, and the second step is the full one. A limit of one step shows which step it was
    for side, full in ((-1, False), (0, False), (1, True)):
        value = 3 * 10**19 + side
        for name, rows, b, jump_end in (
            ("primal", [(1, 1)], [value], PRIMAL_JUMP),
            ("dual", [(1, 1), (value, 0)], [0], DUAL_JUMP),
        ):
            options = {**jump("Primal"), "stepLengthReduction": "0.7"}
            if name == "dual":
                options["detectDualFeasibleJump"] = None
            problem = lambda rows=rows, b=b: Problem.of_scalars(rows, b, b[0])
            yield Case(f"{name} jump {side:+d} from the cutoff", problem, jump_end, options)
            yield Case(
                f"{name} jump {side:+d} from the cutoff, first step",
                problem,
                jump_end if full else MAX_ITERATIONS,
                {**options, "maxIterations": 1},
            )
    # Without an objective, is there a y in an interval? The primal equation x_1 = x_2 holds after one step. If a y exists,
    # c.x >= 0 for all its solutions, and the solver must go on until it has the y
    for low, high in ((1000, 1001), (1, 100), (1001, 1000)):
        yield Case(
            f"a y from {low} to {high}",
            lambda low=low, high=high: Problem.of_scalars([(-low, -1), (high, 1)], [0], 0),
            DUAL_JUMP if low < high else PRIMAL_JUMP,
            {**jump("Primal"), "detectDualFeasibleJump": None},
        )


def ends():
    """Every reason to stop, and other precisions"""
    small = three_blocks
    yield Case("optimum 0", lambda: Problem(61, THREE_BLOCKS, 12, zero_optimum=True))
    yield Case("no objective", lambda: small().dual_question("-1"))
    yield Case("no feasible y", lambda: small().dual_question("1"), NO_DUAL_POINT)
    yield Case("no feasible x", lambda: small().primal_question("-1"), NO_PRIMAL_POINT)
    yield Case("unbounded", lambda: small().unbounded(), NO_PRIMAL_POINT)
    for digits, bits, end in ((41, 256, OPTIMAL), (46, 256, OPTIMAL), (60, 256, NOTHING_FALSE), (60, 512, OPTIMAL),
                              (165, 1024, NOTHING_FALSE), (165, 1088, OPTIMAL), (250, 1472, NOTHING_FALSE), (250, 1728, OPTIMAL)):  # fmt: skip
        name = f"almost parallel constraints, 1e-{digits}, {bits} bits"
        yield Case(name, lambda digits=digits: almost_parallel(digits), end, {"precision": bits})
    for bits in (192, 512):
        yield Case(f"{bits} bits", small, OPTIMAL, {"precision": bits})
    for name, end, options in (
        ("find primal", PRIMAL_FEASIBLE, {"findPrimalFeasible": None}),
        ("find dual", DUAL_FEASIBLE, {"findDualFeasible": None}),
        ("iterations", MAX_ITERATIONS, {"maxIterations": 7}),
        ("runtime", MAX_RUNTIME, {"maxRuntime": 0}),
        ("complementarity", MAX_COMPLEMENTARITY, {"maxComplementarity": "1e30"}),
        ("primal step", PRIMAL_STEP, {"minPrimalStep": "0.95"}),
        ("dual step", DUAL_STEP, {"minDualStep": "0.95"}),
        ("start off scale", NOTHING_FALSE, {"initialMatrixScalePrimal": "1e-60"}),
    ):
        yield Case(f"stop: {name}", small, end, options)


def almost_parallel(digits):
    """u + v <= 1 and u + (1 + q) v <= 1 with q = 10^-digits, maximize their sum: cond(Q) is about 1 / q^2"""
    q = "0" * (digits - 1) + "1"
    return Problem.of_scalars([(1, 1, 1), (1, 1, "1." + q)], [2, "2." + q], 2)


def stopping_rule():
    """At the start both objectives are equal and wrong, and all errors are below 1e-30, but one of them isn't small in the
    problem's own units: the error of the named equation or matrix. The solver must not stop there"""
    optimum_elsewhere = lambda x, Y: tuple((x_p, x_p, Y_p) for x_p, Y_p in zip(x, Y))
    tiny = "1e-60"
    for part, rows, b, optimum, units, y, blocks in (
        ("b", [("1", "1e-32", 0), ("1", 0, "1e-32"), ("1", 0, "-1e-32")], ["3e-32", "-1e-32"], 4, None,
         ["1e32", "1e32"], optimum_elsewhere(["1", "1", tiny], [tiny, tiny, "2"])),
        ("c", [("2e-32", 1, 0), (0, 0, 1), ("1.5e-32", 1, 0)], ["1e32", "1e32"], "1.5", None,
         ["1e-32", "1e-32"], optimum_elsewhere(["1e32", "1e32", tiny], ["1e-92", "1e-92", "5e-33"])),
        # x_1 = -1, which only X_1 = 1e-40 x_1 forbids, and Y_1 vanishes there
        ("X", [(1, -1), (1, 1)], [1], 1, [-20, -20],
         ["-1"], (("-1", tiny, "1e-20"), (tiny, "1e-100", "2e40"))),
        ("y.p", [(1, "1e-40", 0), (1, 0, 1)], ["1e-40", 1], 2, None,
         ["0.5e40", "1"], (("0.5", "0.5", "0.5"), ("1", "1", tiny))),
        ("x.d", [(1, 1), ("5e-81", "1e-80")], [1], "0.5", None,
         ["0.75"], (("0.5", "0.5", "0.25"), ("5e79", "5e79", "1e-140"))),
        ("Tr P Y", [(2, 1, 0), (-1, -1, 0), (1, 0, 1)], [1, 1], 3, [0, -20, 0],
         ["1.5", "1"], (("0.5", "0.5", "0.5"), ("-0.5", tiny, "0.5e40"), ("1", "1", tiny))),
    ):  # fmt: skip
        yield Case(
            f"wrong optimum at the start, seen by {part}",
            lambda rows=rows, b=b, optimum=optimum, units=units: Problem.of_scalars(rows, b, optimum, units),
            OPTIMAL,
            {"precision": 512},
            start=(y, blocks),
        )
    # Here the errors can't be computed as well as asked for, and the solver must stop all the same
    rows = [(0, 1, "1e-32"), (1, -1, 0), (2, -1, 0)]
    yield Case("rounding floor", lambda: Problem.of_scalars(rows, ["1e-32", "1e-32"], 1), OPTIMAL, {"precision": 160})
    # And here it must not stop: x_1 + (1 + e) x_2 = 1 + e/2 is violated by e/2, 3000 units in the last place. That is more
    # than a rounding error, also next to 1022 rows that don't matter
    e, f = 6000 * Decimal(2) ** -192, Decimal(2) ** -150
    many_rows = [(1, 1, 1), (2, 1, 1 + e)] + [(1, 0, 0)] * 1022
    yield Case(
        "wrong optimum at the start, many rows",
        lambda: Problem.of_scalars(many_rows, [1, 1 + e / 2], "1.5"),
        NOTHING_FALSE,
        {"precision": 160, "primalErrorThreshold": "1e-200", "dualErrorThreshold": "1e-200"},
        start=([1 - f, 0], [(1 - f, 1 - f, f), (f, f, 1 + f)] + [(f, f, 1)] * 1022),
    )


def write_point(folder, y, blocks):
    """As sdpb writes a solution, and a checkpoint in text. blocks: x, X, Y of each 1x1 block"""

    def write(name, values):
        (folder / f"{name}.txt").write_text(f"{len(values)} 1\n" + "".join(f"{value}\n" for value in values))

    folder.mkdir()
    write("y", y)
    for j, (x, X, Y) in enumerate(blocks):
        write(f"x_{j}", [x])
        write(f"X_matrix_{2 * j}", [X])
        write(f"Y_matrix_{2 * j}", [Y])


def edit(name, change):
    def damage(folder):
        data = json.loads((folder / name).read_text())
        change(data)
        (folder / name).write_text(json.dumps(data))

    return damage


def entry_of_B(text):
    return edit("block_data_0.json", lambda data: data["B"][3].__setitem__(2, text))


# What is done to the folder of three_blocks(). The solver must refuse it, with a message and without out.txt
DAMAGES = {
    "a word for a number": entry_of_B("abc"),
    "nothing for a number": entry_of_B(""),
    "nan": entry_of_B("nan"),
    "text after a number": entry_of_B("1.5x"),
    "a comma in a number": entry_of_B("1,5"),
    "two points in a number": entry_of_B("1.2.3"),
    "an exponent without digits": entry_of_B("1e"),
    "a word in b": edit("objectives.json", lambda data: data["b"].__setitem__(0, "abc")),
    "a word in a basis": edit("block_data_1.json", lambda data: data["bilinear_bases_even"][0].__setitem__(0, "abc")),
    "no blocks": edit("control.json", lambda data: data.update(num_blocks=0)),
    "a row of B missing": edit("block_data_0.json", lambda data: data["B"].pop()),
    "an entry of B missing": edit("block_data_0.json", lambda data: data["B"][3].pop()),
    "an entry of b missing": edit("objectives.json", lambda data: data["b"].pop()),
    "a point of a basis missing": edit("block_data_0.json", lambda d: [q.pop() for q in d["bilinear_bases_even"]]),
    "a file cut short": lambda f: (f / "block_data_0.json").write_text((f / "block_data_0.json").read_text()[:-200]),
    "a file missing": lambda folder: (folder / "block_data_1.json").unlink(),
}


@dataclass(frozen=True)
class Gap:
    """What SDPB can't do yet. The change that brings it takes the gap out of the list"""

    what: str
    faults: tuple  # regular expressions: the faults it shows. One that is missing or another one beside them is a failure

    wrong_value: Optional[Decimal] = None
    tolerance: Decimal = Decimal("1e-25")

    def explains(self, faults):
        if self.wrong_value is not None:
            for side in ("primal", "dual"):
                values = [Decimal(fault.split(" reported ")[1]) for fault in faults
                          if fault.startswith(f"{side} objective is off") and " reported " in fault]
                if len(values) != 1 or abs(values[0] - self.wrong_value) > self.tolerance * max(1, abs(self.wrong_value)):
                    return False
        found = [[bool(re.search(expected, fault)) for expected in self.faults] for fault in faults]
        return bool(found) and all(map(any, found)) and all(map(any, zip(*found)))


OFF_BY = r"off by [0-9.]+e[+-]?[0-9]+"
WRONG_OBJECTIVES = (f"^primal objective is {OFF_BY} reported ", f"^dual objective is {OFF_BY} reported ")
PRIMAL_EQUATIONS, DUAL_EQUATIONS = f"^the primal equations are {OFF_BY} in", f"^the dual equations are {OFF_BY} in"
TRACE = "^Tr.X Y. is [0-9.]+e.[0-9]+ at the optimum$"


def wrong_optimum(what, value, *faults, tolerance="1e-25"):
    return Gap(what, (*WRONG_OBJECTIVES, *faults), Decimal(value), Decimal(tolerance))


# The error of X counts relative to the largest entry of all blocks, which hides that x_2 = -1, where the objective is 2
FAR_UNITS = "an optimum when one constraint's units are far below the others'"
# An error counts as small if it is below its threshold, however small the numbers in its equation are
WRONG_START = "to go on from a start that solves the equations only by the size of the error, not in the problem's units"
# Another error message is a failure too, also a better one: whoever adds it takes these out of the list, or changes the text here
OUT_OF_DIGITS = Gap(
    "to say that the solve needs more digits, or to do with those it has",
    ("^exit 1 and no out.txt: Error when computing Cholesky.Q.",),
)

WRONG_JUMP = Gap(
    "to go on when the primal equations hold and that doesn't exclude a y",
    ('^"primal feasible jump detected" and not "dual feasible jump detected"$',),
)

# By the beginning of the check's name
KNOWN_GAPS = {
    # This case asks for only 1e-10 in the relative gap and equations.
    "one constraint in units of 1e-16": wrong_optimum(FAR_UNITS, 2, PRIMAL_EQUATIONS, TRACE, tolerance="1e-9"),
    "one constraint in units of 1e-80": wrong_optimum(FAR_UNITS, 2, PRIMAL_EQUATIONS),
    "wrong optimum at the start, seen by b": wrong_optimum(WRONG_START, 2, PRIMAL_EQUATIONS),
    "wrong optimum at the start, seen by c": wrong_optimum(WRONG_START, 2, DUAL_EQUATIONS),
    "wrong optimum at the start, seen by X": wrong_optimum(WRONG_START, -1, PRIMAL_EQUATIONS),
    "wrong optimum at the start, seen by y.p": wrong_optimum(WRONG_START, "1.5", PRIMAL_EQUATIONS, TRACE),
    "wrong optimum at the start, seen by x.d": wrong_optimum(WRONG_START, "0.75", DUAL_EQUATIONS, TRACE),
    "wrong optimum at the start, seen by Tr P Y": wrong_optimum(WRONG_START, "2.5", PRIMAL_EQUATIONS, TRACE),
    "wrong optimum at the start, many rows": OUT_OF_DIGITS,
    "dual infeasible by 1e-35": OUT_OF_DIGITS,
    "primal infeasible by 1e-35": OUT_OF_DIGITS,
    "almost parallel constraints, 1e-41, 256 bits": OUT_OF_DIGITS,
    "almost parallel constraints, 1e-46, 256 bits": OUT_OF_DIGITS,
    "almost parallel constraints, 1e-60, 256 bits": OUT_OF_DIGITS,
    "almost parallel constraints, 1e-165": OUT_OF_DIGITS,
    "almost parallel constraints, 1e-250, 1472 bits": OUT_OF_DIGITS,
    "a y from 1000 to 1001": WRONG_JUMP,
    "a y from 1 to 100": WRONG_JUMP,
    "refuses a file cut short": Gap("a message about it", ("^exit 136 without a message of its own$",)),
}


def known_gap(name):
    return next((gap for start, gap in KNOWN_GAPS.items() if name.startswith(start)), None)


def all_cases():
    for family in (shapes, zeros, units, questions, ends, stopping_rule):
        yield from family()

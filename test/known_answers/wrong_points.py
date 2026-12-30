"""Solutions made by hand, to see that run.py accepts a right one and not the wrong ones. No solver is needed.

The problem is almost_parallel(): maximize 2 u + (2 + q) v with u + v <= 1 and u + (1 + q) v <= 1. The optimum is 2, at (1, 0). A
wrong y can have terms of size 1 / q that cancel. An error of size 1 is small beside them."""

from dataclasses import dataclass
from decimal import Decimal

from problems import almost_parallel, write_point


@dataclass(frozen=True)
class Written:
    """What the solver could have written: y, the 1x1 matrices x = X and Y, and the two objectives. The faults are the beginnings of
    what run.py has to say about it. Each of its checks is named by some solution here, so that none can be lost unseen"""

    what: str
    faults: tuple
    y: tuple = (1, 0)
    X: tuple = ("1", "1")
    Y: tuple = ("1e-60", "1e-60")
    objectives: tuple = ("2", "2")


def written_points(digits):
    q = Decimal(f"1e-{digits}")
    half = Decimal("0.5")
    objectives = ("primal objective is off", "dual objective is off")
    primal_objective, dual_objective = "the primal point has the objective", "the dual point has the objective"
    primal_equations, dual_equations = "the primal equations are off", "the dual equations are off"
    yield Written("the right one", ())
    yield Written("reported objectives that aren't the optimum", objectives, objectives=("1", "3"))
    yield Written("another objective", (dual_objective,), y=(-1 / q, 1 / q), Y=("1", "1e-40"))
    yield Written("a slack of -1/2, where Y is 1", (dual_equations,), y=(half - 1 / q, 1 / q), Y=("1", "1"))
    yield Written("a slack of -1/2, where Y is 1e-40", (dual_equations,), y=(half - 1 / q, 1 / q), Y=("1e-40", "1e-40"))
    yield Written("x that doesn't solve its equations", (primal_objective, primal_equations), X=("1", "2"))
    yield Written("a negative X", ("the primal matrices are not positive",), X=("2", "-1e-30"))
    yield Written("a negative Y", ("the dual matrices are not positive",), Y=("1e-60", "-1e-60"))
    # Every other check allows errors of 1e-25
    yield Written("only Tr(X Y) too large", ("Tr(X Y) is",), y=(1 - Decimal("9e-26"), 0), Y=("1.5e-25", "1.5e-25"))


def cases():
    """name, the problem, and what the solver wrote"""
    for digits in (24, 41, 46, 60, 250):
        for point in written_points(digits):
            yield f"{point.what}, 1e-{digits}", almost_parallel(digits), point


def write(folder, point):
    write_point(folder, point.y, tuple(zip(point.X, point.X, point.Y)))

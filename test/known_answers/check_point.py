"""Checks the point that the solver wrote against the exact problem, in 400 digits and without the solver's arithmetic."""

from dataclasses import dataclass
from decimal import Decimal


@dataclass
class Point:
    """One side of a solution, x and X or y and Y, as it was written"""

    objective: Decimal  # computed from x or y
    equations: Decimal  # the largest error of an equation, in the problem's units
    least_pivot: Decimal  # of the matrices; not positive if one of them isn't positive definite


def read_matrix(path):
    height, width, *entries = path.read_text().split()
    height, width = int(height), int(width)
    if len(entries) != height * width:
        raise ValueError(f"{path.name} has {len(entries)} entries and says {height} x {width}")
    values = [Decimal(x) for x in entries]
    return [values[i * width : (i + 1) * width] for i in range(height)]


def read_vector(path, size):
    matrix = read_matrix(path)
    if len(matrix) != size or any(len(row) != 1 for row in matrix):
        raise ValueError(f"{path.name} is not a vector of {size} numbers")
    return [row[0] for row in matrix]


def read_square(path, size):
    matrix = read_matrix(path)
    if len(matrix) != size or any(len(row) != size for row in matrix):
        raise ValueError(f"{path.name} is not a matrix of order {size}")
    return matrix


def least_pivot(matrix):
    """The least pivot of L D L^T after the diagonal is brought to 1. Not positive if the matrix isn't positive definite"""
    n, size = len(matrix), [abs(row[i]).sqrt() or Decimal(1) for i, row in enumerate(matrix)]
    a = [[matrix[i][j] / size[i] / size[j] for j in range(n)] for i in range(n)]
    least = Decimal(1)
    for k in range(n):
        least = min(least, a[k][k])
        if a[k][k] <= 0:
            break
        for i in range(k + 1, n):
            factor = a[i][k] / a[k][k]
            for j in range(k + 1, n):
                a[i][j] -= factor * a[k][j]
    return least


def error_of_sum(terms, unit):
    """|sum| in the given unit. The unit must not come from the returned vector: in a wrong one huge terms can cancel, and an
    error that matters is small beside them"""
    error = abs(sum(terms))
    return error / unit if unit else error and Decimal("Infinity")


def difference(matrix, other, least=Decimal(0)):
    """The largest entry of the difference, relative to the largest entry, or to least if that is larger"""
    largest = max(least, *(abs(entry) for row in matrix for entry in row))
    error = max(abs(a - b) for row, other_row in zip(matrix, other) for a, b in zip(row, other_row))
    return error / largest if largest else error


def sum_A_x(block, parity, x):
    """sum_p A_p x_p, with A_p = (E_rs + E_sr)/2 (x) q_k q_k^T"""
    h = block.heights[parity]
    result = [[Decimal(0)] * (block.dim * h) for _ in range(block.dim * h)]
    for (r, s, k), x_p in zip(block.rows, x):
        q = block.scaled_point(parity, k)
        for a in range(h):
            for b in range(h):
                term = q[a] * q[b] * x_p / 2
                result[r * h + a][s * h + b] += term
                result[s * h + a][r * h + b] += term
    return result


class Units:
    """How large an error has to be to matter. All of it comes from the problem and nothing from the solver's point"""

    def __init__(self, problem):
        self.objective = max(Decimal(1), abs(problem.optimum or 0))
        # Of each equation of B^T x = b: b, or the largest coefficient before the change of units, since x is about 1 there
        self.equations = [
            scale * max(abs(b), *(abs(row[n]) for B in problem.B for row in B))
            for n, (b, scale) in enumerate(zip(problem.b, problem.column_scales()))
        ]
        self.problem = problem

    def shares(self, j):
        """For each row p of block j: how large the term of x_p = 1 is in an equation or in the objective, in their units"""
        block = self.problem.blocks[j]
        return [
            max([abs(entry) / self.equations[n] for n, entry in entries] + [abs(c_p * block.row_scale(p)) / self.objective])
            for p, (entries, c_p) in enumerate(zip(self.problem.scaled_B(j), self.problem.c[j]))
        ]


def primal_point(problem, out):
    """B^T x = b, X = sum_p A_p x_p > 0, and c.x. Where a block's x and X vanish at the optimum, the error of X is relative to
    what X would be if the block's x were as large as the equations and the objective allow"""
    units = Units(problem)
    equations = [[-b * scale] for b, scale in zip(problem.b, problem.column_scales())]
    objective, errors, pivots = Decimal(0), [], []
    for j, block in enumerate(problem.blocks):
        x = read_vector(out / f"x_{j}.txt", len(block.rows))
        for p, (x_p, entries) in enumerate(zip(x, problem.scaled_B(j))):
            objective += problem.c[j][p] * block.row_scale(p) * x_p
            for n, entry in entries:
                equations[n].append(entry * x_p)
        allowed_x = [1 / share if share else Decimal(0) for share in units.shares(j)]
        for parity in block.parities():
            X = read_square(out / f"X_matrix_{2 * j + parity}.txt", block.dim * block.heights[parity])
            allowed_X = max(max(map(abs, block.scaled_point(parity, k))) ** 2 * x_p for (_, _, k), x_p in zip(block.rows, allowed_x))
            errors.append(difference(X, sum_A_x(block, parity, x), allowed_X))
            pivots.append(least_pivot(X))
    errors += map(error_of_sum, equations, units.equations)
    return Point(objective, max(errors), min(pivots))


def dual_point(problem, out, optimal):
    """Tr(A_p Y) + (B y)_p = c_p, Y = Y^T > 0, and b.y. The unit of an equation is c_p or its largest term with Y. At an optimum
    both can vanish. There it is at least an error that would change the objective by its own unit, with x_p as large as
    the primal problem allows"""
    y = read_vector(out / "y.txt", problem.N)
    objective = sum(b * scale * y_n for b, scale, y_n in zip(problem.b, problem.column_scales(), y))
    units = Units(problem)
    errors, pivots = [], []
    for j, block in enumerate(problem.blocks):
        Y = {p: read_square(out / f"Y_matrix_{2 * j + p}.txt", block.dim * block.heights[p]) for p in block.parities()}
        allowed = [share * units.objective for share in units.shares(j)] if optimal else [Decimal(0)] * len(block.rows)
        for p, entries in enumerate(problem.scaled_B(j)):
            r, s, k = block.rows[p]
            terms = [-problem.c[j][p] * block.row_scale(p)]
            for parity in Y:
                q, h = block.scaled_point(parity, k), block.heights[parity]
                terms += [q[a] * Y[parity][r * h + a][s * h + b] * q[b] for a in range(h) for b in range(h)]
            unit = max(allowed[p], *map(abs, terms))
            errors.append(error_of_sum(terms + [entry * y[n] for n, entry in entries], unit))
        errors += [difference(matrix, list(zip(*matrix))) for matrix in Y.values()]
        pivots += map(least_pivot, Y.values())
    return Point(objective, max(errors), min(pivots))


def trace_XY(problem, out):
    """Zero at an optimum. X and Y have the same objective only if it is"""
    total = Decimal(0)
    for j, block in enumerate(problem.blocks):
        for parity in block.parities():
            X, Y = (read_square(out / f"{name}_matrix_{2 * j + parity}.txt", block.dim * block.heights[parity]) for name in "XY")
            total += sum(x * y for X_row, Y_row in zip(X, Y) for x, y in zip(X_row, Y_row))
    return total

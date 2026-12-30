"""Semidefinite programs made from their answer, with any block sizes and any zeros in B.

In SDPB's notation (SDP_Solver.hxx), for the rows p = (r <= s, point k) of each block,

    primal:  minimize c.x   where X = sum_p A_p x_p >= 0,  B^T x = b
    dual:    maximize b.y   where Tr(A_p Y) + (B y)_p = c_p,  Y >= 0
    A_p = (E_rs + E_sr)/2 (x) q_k q_k^T, once for each of the two bases q.

Choose integer x*, y* and X*, Y* >= 0 with X* Y* = 0, any B, and set b = B^T x*, c_p = Tr(A_p Y*) + (B y*)_p. Then b.y* is
the optimum. Two conditions on B give both problems interior points, so that the solver can converge to it:

    B^T (x0 - x*) = 0         for an x0 with X0 > 0: the last row that a column has is chosen to make this sum zero;
    B e_0 = Tr(A (Y* - Y0))   for a Y0 > 0: then y0 = y* + e_0 is interior.

The matrices are diagonal in the basis's index: the first points ("support") have q_k = e_k, and X* lives on them. A change of
basis afterwards leaves b, c and B alone. All numbers are integers until change_units().
"""

import json
import random
from decimal import Decimal, DefaultContext, setcontext
from fractions import Fraction

DefaultContext.prec = 400  # also for threads started later
setcontext(DefaultContext)


class Block:
    def __init__(self, rng, dim, points, support):
        self.dim, self.points = dim, points
        self.heights = [(points + 1) // 2, points // 2]
        parities = [h for h in self.heights if h > 0]
        self.support = min(support, min(parities), points - (points > 1))
        while True:
            self.bases = [
                [
                    [int(a == k) if k < self.support else rng.randint(-2, 2) for k in range(points)]
                    for a in range(h)
                ]
                for h in self.heights
            ]
            if self.is_generic():
                break
        self.v = [[1] + [rng.randint(-1, 1) for _ in range(dim - 1)] for _ in range(self.support)]
        self.rows = [(r, s, k) for s in range(dim) for r in range(s + 1) for k in range(points)]
        # X* = sum_k v_k v_k^T (x) e_k e_k^T
        self.x_star = [
            self.v[k][r] * self.v[k][s] * (1 if r == s else 2) if k < self.support else 0 for r, s, k in self.rows
        ]
        self.x_inner = [int(r == s) for r, s, _ in self.rows]
        # Y0 = 1, and Y* = |v_k|^2 - v_k v_k^T at index k of the support, 1 at the others
        self.trace_Y0 = [
            int(r == s) * sum(q[k] ** 2 for basis in self.bases for q in basis) for r, s, k in self.rows
        ]
        self.trace_Y_star = [
            sum(self.y_star(a, r, s) * q[k] ** 2 for basis in self.bases for a, q in enumerate(basis))
            for r, s, k in self.rows
        ]
        self.point_exponent = [0] * points
        self.basis_exponent = [[0] * h for h in self.heights]
        self.matrix_exponent = [0] * dim

    def y_star(self, a, r, s):
        if a >= self.support:
            return int(r == s)
        v = self.v[a]
        return int(r == s) * sum(c * c for c in v) - v[r] * v[s]

    def parities(self):
        return [parity for parity in (0, 1) if self.heights[parity]]

    def row_exponent_of(self, p):
        r, s, k = self.rows[p]
        return 2 * self.point_exponent[k] + self.matrix_exponent[r] + self.matrix_exponent[s]

    def row_scale(self, p):
        return Decimal(10) ** self.row_exponent_of(p)

    def scaled_point(self, parity, k):
        """q_k as it is written"""
        return [
            row[k] * Decimal(10) ** (self.point_exponent[k] + e)
            for row, e in zip(self.bases[parity], self.basis_exponent[parity])
        ]

    def is_generic(self):
        """The A_p are independent, and sum_k q_k q_k^T > 0"""
        products = [
            [basis[a][k] * basis[b][k] for basis in self.bases for a in range(len(basis)) for b in range(a + 1)]
            for k in range(self.points)
        ]
        return rank(products) == self.points and all(rank(b) == len(b) for b in self.bases if b)

    def mix_basis(self, rng):
        for basis in self.bases:
            for a in range(1, len(basis)):
                other, factor = rng.randrange(a), rng.choice([-1, 1])
                basis[a] = [x + factor * z for x, z in zip(basis[a], basis[other])]


def rank(rows, prime=(1 << 61) - 1):
    rows, result = [[x % prime for x in row] for row in rows], 0
    for column in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(result, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[result], rows[pivot] = rows[pivot], rows[result]
        inverse = pow(rows[result][column], -1, prime)
        for i in range(result + 1, len(rows)):
            factor = rows[i][column] * inverse % prime
            if factor:
                rows[i] = [(x - factor * z) % prime for x, z in zip(rows[i], rows[result])]
        result += 1
    return result


class Problem:
    """blocks: a list of (dim, points, support). num_variables: N. first_row(block, column) is the row in which the column
    begins in the block, or None for a column that is zero there. Column 0 has no zeros."""

    def __init__(self, seed, blocks, num_variables, first_row=lambda block, column: 0, zero_optimum=False):
        rng = random.Random(seed)
        self.blocks = [Block(rng, *shape) for shape in blocks]
        self.N = num_variables
        # Tr X0 Y* + Tr X* Y0 - Tr X0 Y0 = 0 is needed too: scale Y* and Y0
        dot = lambda u, v: sum(a * b for a, b in zip(u, v))
        inner_star = sum(dot(b.x_inner, b.trace_Y_star) for b in self.blocks)
        rest = sum(dot(b.x_inner, b.trace_Y0) - dot(b.x_star, b.trace_Y0) for b in self.blocks)
        ratio = Fraction(inner_star, rest)
        assert ratio > 0
        scale_star, scale_0 = ratio.denominator, ratio.numerator
        self.y = [0] * self.N if zero_optimum else [rng.choice([-2, -1, 1, 2]) for _ in range(self.N)]
        self.B = [[[0] * self.N for _ in b.rows] for b in self.blocks]
        for block, B in zip(self.blocks, self.B):
            for p in range(len(block.rows)):
                B[p][0] = scale_star * block.trace_Y_star[p] - scale_0 * block.trace_Y0[p]
        for n in range(1, self.N):
            begins = [first_row(j, n) for j in range(len(self.blocks))]
            last = max(j for j, begin in enumerate(begins) if begin is not None)
            total = 0
            for j, begin in enumerate(begins):
                if begin is None:
                    continue
                block = self.blocks[j]
                for p in range(begin, len(block.rows)):
                    if (j, p) == (last, len(block.rows) - 1):
                        break
                    value = rng.choice([-3, -2, -1, 1, 2, 3])
                    self.B[j][p][n] = value
                    total += value * (block.x_inner[p] - block.x_star[p])
            assert self.blocks[last].x_star[-1] == 0
            self.B[last][-1][n] = -total
        assert rank([row for B in self.B for row in B]) == self.N, "B has dependent columns"
        self.b = [
            sum(B[p][n] * block.x_star[p] for block, B in zip(self.blocks, self.B) for p in range(len(B)))
            for n in range(self.N)
        ]
        self.c = [
            [scale_star * block.trace_Y_star[p] + dot(B[p], self.y) for p in range(len(B))]
            for block, B in zip(self.blocks, self.B)
        ]
        self.optimum = Decimal(dot(self.b, self.y))
        self.column_exponent = [0] * self.N
        for block in self.blocks:
            block.mix_basis(rng)

    @classmethod
    def of_scalars(cls, rows, b, optimum, units=None):
        """1x1 blocks x_p >= 0 with the given rows (c, B_1, ..., B_N). units: the powers of ten in which the solver sees q_p"""
        self = cls.__new__(cls)
        self.N, self.b, self.optimum = len(b), list(map(Decimal, b)), Decimal(optimum)
        self.blocks, self.B, self.c, self.column_exponent = [], [], [], [0] * len(b)
        for c, *row in rows:
            self.add_scalar_block(Decimal(c), list(map(Decimal, row)))
        for block, unit in zip(self.blocks, units or []):
            block.basis_exponent[0][0] = unit
        return self

    def add_scalar_block(self, c, row):
        block = Block(random.Random(0), 1, 1, 0)
        block.bases = [[[1]], []]
        self.blocks.append(block)
        self.c.append([c])
        self.B.append([row])

    def dual_question(self, offset):
        """Is there a y with b.y >= optimum + offset? For offset > 0 the dual problem has no feasible point."""
        self.add_scalar_block(-self.optimum - Decimal(offset), [-b for b in self.b])
        self.b = [0] * self.N
        self.optimum = Decimal(0) if Decimal(offset) < 0 else None
        return self

    def primal_question(self, offset):
        """Is there an x with c.x + slack = optimum + offset? For offset < 0 the primal problem has no feasible point."""
        for B, c in zip(self.B, self.c):
            for row, c_p in zip(B, c):
                row.append(c_p)
        self.N += 1
        self.column_exponent.append(0)
        self.b.append(self.optimum + Decimal(offset))
        self.add_scalar_block(0, [0] * (self.N - 1) + [1])
        self.c = [[0] * len(c) for c in self.c]
        self.optimum = Decimal(0) if Decimal(offset) > 0 else None
        return self

    def unbounded(self):
        """b.y grows for ever along y_0, which adds Y0 to Y"""
        for block, B, c in zip(self.blocks, self.B, self.c):
            for p, trace in enumerate(block.trace_Y0):
                c[p] += (-trace - B[p][0]) * self.y[0]
                B[p][0] = -trace
        self.b[0], self.optimum = 1, None
        return self

    def change_units(self, seed, columns=0, points=0, basis=0, matrix=0):
        """Multiplies by random powers of ten between 10^-spread and 1: columns of B (with b), points (q_k, and the rows of
        c and B by the square), rows of the bases, and rows of the matrix (r, s). None changes the optimum."""
        rng = random.Random(seed)

        def exponents(spread, count):
            """The whole spread is used, whatever the count"""
            result = [-rng.randint(0, spread) for _ in range(count)]
            if count > 1:
                first, last = rng.sample(range(count), 2)
                result[first], result[last] = 0, -spread
            return result

        self.column_exponent = exponents(columns, self.N)
        for block in self.blocks:
            block.point_exponent = exponents(points, block.points)
            block.basis_exponent = [exponents(basis, h) for h in block.heights]
            block.matrix_exponent = exponents(matrix, block.dim)
        return self

    def column_scales(self):
        return [Decimal(10) ** e for e in self.column_exponent]

    def scaled_B(self, j):
        """The nonzero entries (n, B_pn) of each row p of block j, as they are written"""
        scales = self.column_scales()
        return [
            [(n, x * scales[n] * self.blocks[j].row_scale(p)) for n, x in enumerate(row) if x]
            for p, row in enumerate(self.B[j])
        ]

    def write(self, folder):
        folder.mkdir(parents=True)

        def dump(name, data):
            (folder / name).write_text(json.dumps(data))

        def text(value, exponent):
            return f"{value}e{exponent}" if value and exponent else str(value)

        dump("control.json", {"num_blocks": len(self.blocks), "command": "test/known_answers"})
        dump("objectives.json", {"constant": "0", "b": [text(b, e) for b, e in zip(self.b, self.column_exponent)]})
        for j, block in enumerate(self.blocks):
            dump(f"block_info_{j}.json", {"dim": block.dim, "num_points": block.points})
            row_exponent = [block.row_exponent_of(p) for p in range(len(block.rows))]
            even, odd = (
                [
                    [text(x, e + block.point_exponent[k]) for k, x in enumerate(row)]
                    for row, e in zip(basis, exponents)
                ]
                for basis, exponents in zip(block.bases, block.basis_exponent)
            )
            data = {
                "bilinear_bases_even": even,
                "bilinear_bases_odd": odd,
                "c": [text(c, e) for c, e in zip(self.c[j], row_exponent)],
                "B": [
                    [text(x, e + f) for x, f in zip(row, self.column_exponent)]
                    for row, e in zip(self.B[j], row_exponent)
                ],
            }
            dump(f"block_data_{j}.json", data)

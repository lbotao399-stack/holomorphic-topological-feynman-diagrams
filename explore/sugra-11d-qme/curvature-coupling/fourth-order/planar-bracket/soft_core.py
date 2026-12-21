"""Exact four-loop soft polynomial and its two period coordinates.
The default replay checks point evaluations. It does not expand all monomials.
"""

import json
import subprocess
import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations, pairwise, permutations
from math import comb, factorial, prod
from pathlib import Path

from flint import fmpz_mat

root = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parents[5]
)
home = root / "deepen/o3/higher_orders"
sys.path[:0] = [
    str(root / "code"),
    str(home / "four_loop_reduction"),
    str(root / "explore/circuit-general/cores"),
]
import four_point
import gutil
import odd_three_point
from halfq import gamma
from htk import brute
from htk.graph import Graph

graphs = json.loads((home / "four-loop-graphs.json").read_text())
pole = F(31, 2)


def exact(a, b):
    q, r = divmod(a, b)
    assert r == 0
    return int(q)


def sign(perm):
    return (-1) ** sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :])


def frint(x):
    return exact(x.numerator, x.denominator)


def area(p, q):
    return p[0] * q[1] - p[1] * q[0]


def multiply(p, q, k):
    out = [0] * (k + 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            if i + j <= k:
                out[i + j] += x * y
    return out


class Soft:
    def __init__(self, index, t):
        self.index = index
        self.t = t
        self.chains = graphs[index]["chains"]
        self.g = Graph(10, [e for c in self.chains for e in pairwise(c)])
        self.flags = [[] for _ in range(10)]
        for e, (a, b) in enumerate(self.g.edges):
            self.flags[a].append(2 * e)
            self.flags[b].append(2 * e + 1)
        for i in range(4):
            self.flags[6 + i].append(26 + i)
        self.shuffle = sign([w for v in self.flags for w in v])
        C = self.g.cycle_matrix()
        A = fmpz_mat(C)
        L = fmpz_mat([[r[j] * t[j] for j in range(13)] for r in C]) * A.transpose()
        self.U = int(L.det())
        B = A.transpose() * (L.inv() * self.U) * A
        B = [[frint(x) for x in row] for row in B.tolist()]
        self.rows = []
        for J in combinations(range(1, 13), 4):
            d = int(fmpz_mat([[r[j] for j in J] for r in C]).det())
            if not d:
                continue
            H = tuple(i for i in range(1, 13) if i not in J)
            a, b, c, e = J
            pf = B[a][b] * B[c][e] + B[a][c] * B[b][e] + B[a][e] * B[b][c]
            if pf:
                self.rows.append((sign(J + H) * d * pf, H))
        self.C = C
        self.response = [
            [frint(x * self.U) for x in r[6:]] for r in brute.response(self.g, t)
        ]

    def flow(self, p):
        return [
            tuple(sum(a * b for a, b in zip(s, row)) for s in zip(*p[:3]))
            for row in self.response
        ]

    def factors(self, y):
        # The projective pivot is edge zero. Use the Pfaffian before the holomorphic rows.
        psi = [[r[j] * y[j][i] for j in range(13)] for i in range(2) for r in self.C]
        num = sum(
            c * int(fmpz_mat([[r[j] for j in H] for r in psi]).det())
            for c, H in self.rows
        )
        bare = exact(num, self.t[0] * self.U**7)
        flags = [(-a, -b) if w == 0 else (a, b) for a, b in y for w in range(2)]
        areas = [exact(area(flags[j], flags[k]), self.U) for j, k, _ in self.flags]
        return bare, areas

    def soft(self):
        total = lower = 0
        for perm in permutations(range(4)):
            values = []
            for tau in (0, 1, -1, 2, -2):
                p = [(-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1)]
                values.append(self.factors(self.flow([p[i] for i in perm])))
            (b0, z0), (b1, z1), (bm, zm), (b2, z2), (bn, zn) = values
            assert not b0 and not z0[6 + perm.index(0)]
            assert all(
                2 * x == y + z == w + h and 2 * (y - z) == w - h
                for x, y, z, w, h in zip(z0, z1, zm, z2, zn)
            )
            # Degree at most four in tau by the common rank-one source shift.
            b = [
                0,
                exact(8 * (b1 - bm) - b2 + bn, 12),
                exact(16 * (b1 + bm) - b2 - bn, 24),
                0,
            ]
            for x, y in zip(z0, z1):
                b = multiply(b, [x, y - x], 3)
            assert b[0] == b[1] == 0
            lower += sign(perm) * b[2]
            total += sign(perm) * b[3]
        assert lower == 0
        return self.shuffle * total

    def direct(self):
        p = [(2, 1), (1, 4), (-2, 3), (-1, -8)]
        value = brute.density(self.g, self.t, [(0, 0)] * 6 + p, T=1, check_basic=True)
        assert value.radicand == self.U
        assert 4 * self.U**5 * value.coeff == self.factors(self.flow(p))[0]


def period(index, alpha, pole=pole):
    """Multipliers of pi^2 and pi^4 of the nine-edge scalar."""
    assert 3 <= index <= 49
    core = tuple((p[0], p[-1]) for p in graphs[index]["chains"])
    assert gutil.convergent(core, alpha, pole)
    if index >= 11:
        order = (
            (1, 2, 5, 4, 3, 8, 0, 6, 7) if index < 39 else (0, 1, 2, 3, 5, 6, 4, 7, 8)
        )
        name = "prism" if index < 39 else "K33"
        return odd_three_point.integrate(name, tuple(alpha[j] for j in order), pole)
    a, b, c, d, e, f, h, i, j = alpha
    merged = i + j - pole
    w = merged + b + f

    def g(q):
        return gamma(q)[0]

    factor = (
        g(pole - i) * g(pole - j) / g(2 * pole - i - j) * g(merged) * g(b) * g(f) / g(w)
    )
    return tuple(
        factor * x for x in odd_three_point.tetrahedron((a, w, c), (d, h, e), pole)
    )


def functional(index, b):
    """Apply to a collected monomial of the signed polynomial 4 U^(31/2) D times the ten areas."""
    assert len(b) == 13 and sum(b) == 49 and min(b) >= 0
    row = graphs[index]
    cursor = 0
    alpha = []
    for p in row["chains"]:
        end = cursor + len(p) - 1
        alpha.append(sum(b[cursor:end]) + end - cursor)
        cursor = end
    factor = F(
        prod(map(factorial, b)), 4 * row["aut"] * prod(factorial(j - 1) for j in alpha)
    )
    return tuple(factor * x for x in period(index, tuple(alpha)))


def worker(index, alpha):
    edges = [(p[0], p[-1]) for p in graphs[index]["chains"]]
    query = {"q": "31/2", "edges": edges, "coefficients": [[alpha, 1]]}
    run = subprocess.run(
        [sys.executable, "-IB", str(root / "code/htk/_bulk_period_worker.py")],
        input=json.dumps(query),
        capture_output=True,
        text=True,
        check=True,
    )
    table = json.loads(run.stdout)["coefficients"]
    return tuple(F(table.get(k, 0)) for k in ("sqrtpi^4", "sqrtpi^8"))


def binomial(c, k):
    return comb(c, k) if c >= 0 else (-1) ** k * comb(k - c - 1, k)


@cache
def opposite(c, h, k):
    # Coefficient of (u+v)^k after setting w=2-u-v.
    return (-1) ** (h + k) * sum(
        F(2) ** (c - k + i) * comb(h, i) * binomial(c, k - i)
        for i in range(min(h, k) + 1)
    )


def residue(a, b, c, h):
    i, j = -a - 1, -b - 1
    return sum(
        (-1) ** (m + n)
        * comb(h, m)
        * comb(h, n)
        * comb(i + j - m - n, i - m)
        * opposite(c, h, i + j - m - n)
        for m in range(min(h, i) + 1)
        for n in range(min(h, j) + 1)
    )


def check_residues():
    rows = 0
    for h in (0, 1, 4, 14):
        for a, b, c in (
            (-1, -1, -1),
            (-2, -3, 4),
            (-12, -15, -7),
            (-14, -6, 4),
            (-2, 5, 9),
            (-19, -17, -12),
        ):
            out = sum(
                residue(i, j, k, h) for i, j, k in ((a, b, c), (b, c, a), (c, a, b))
            )
            assert (
                out == 6 * odd_three_point._triangle(tuple(sorted((a, b, c))), h)[1]
            ), (a, b, c, h, out)
            rows += 1
    print("Triangle double residue comparisons", rows)


def check_masters():
    p = [(1, 0), (0, 1), (-1, 1), (0, -2)]
    assert four_point.kernel(0, p) == (F(-1, 10500), 0)
    assert four_point.kernel(4, p) == (F(1, 4536), F(1, 322560))
    print("Bare HT kernels in units of pi^2, pi^4")
    print(0, *four_point.kernel(0, p))
    print(4, *four_point.kernel(4, p))
    print("Scalar checks at pole 31/2")
    for index in (3, 11, 39):
        alpha = (6, 5, 7, 7, 7, 5, 7, 9, 9) if index == 3 else (7,) * 8 + (6,)
        value = period(index, alpha)
        assert value == worker(index, alpha)
        b = []
        for a, chain in zip(alpha, graphs[index]["chains"]):
            b.extend([a + 1 - len(chain)] + [0] * (len(chain) - 2))
        area = functional(index, b)
        assert all(
            x * 4 * graphs[index]["aut"] * prod(factorial(a - 1) for a in alpha)
            == y * prod(map(factorial, b))
            for x, y in zip(area, value)
        )
        print(index, *value, flush=True)


if __name__ == "__main__":
    assert __debug__
    check_masters()
    check_residues()
    print("Graph U and cubic soft polynomial at edge times 1 through 13")
    for i in range(50):
        obj = Soft(i, tuple(range(1, 14)))
        obj.direct()
        value = obj.soft()
        assert value
        print(i, obj.U, value, flush=True)

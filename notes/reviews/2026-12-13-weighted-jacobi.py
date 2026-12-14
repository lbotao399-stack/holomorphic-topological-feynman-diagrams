"""Weighted Jacobi orthogonality and independent two-chain integral checks."""

from functools import cache
from fractions import Fraction as F
from importlib import import_module
from itertools import combinations, product
from math import factorial, comb, prod
from pathlib import Path
import json, sys
import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix
import verify_20261213_bulk3_angular as base

prior = import_module("2026-12-13-dipole-determinant")
check, digest = base.check, base.digest
rise = prior.rise


def beta(a, b):
    return F(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def integral(v, q, u, d):
    """Partial fractions in the power series index, not the Euler variable."""
    check(1 <= u < q and 1 <= v < q and 0 <= d < 1, "Range")
    if not d:
        return beta(v, q - v), F(0)

    def numerator(j):
        return F(factorial(q - v - 1) * rise(j + 1, u - 1), factorial(u - 1))

    residues = {
        k: numerator(-k) / prod(t - k for t in range(v, q) if t != k)
        for k in range(v, q)
    }

    def polynomial(j):
        return numerator(j) / rise(j + v, q - v) - sum(
            x / (j + k) for k, x in residues.items()
        )

    values = [polynomial(j) for j in range(max(1, u + v - q + 1))]
    A = B = F(0)
    n = 0
    while any(values):
        A += values[0] * d**n / (1 - d) ** (n + 1)
        n += 1
        values = [y - x for x, y in zip(values, values[1:])]
    check(n <= max(0, u + v - q), "Polynomial tail")
    for k, x in residues.items():
        A -= x * d ** (-k) * sum(d**i / i for i in range(1, k))
        B -= x * d ** (-k)
    return A, B


def mode(n, q, u, v, d, k):
    """Integrate (lr)^k with simplex moments and normalize by the monic norm."""
    norm = F(
        factorial(k) * rise(n, k) * rise(q - n, k), rise(q, 2 * k) * rise(q + k - 1, k)
    )
    adj = F((-1) ** k * factorial(k), rise(q + k - 1, k)) / norm
    shares = F(rise(n, k) ** 2, rise(u, k) * rise(v, k))
    eta = beta(u + k, q - u + k) / beta(u, q - u)
    weight = adj * shares * eta * d**k
    return [str(weight * x) for x in integral(v + k, q + 2 * k, u + k, d)]


def exterior(edges, ends, resistance):
    tau = u = v = c = Q(0)
    p, r, s, t = ends
    for m in (6, 7):
        for chosen in combinations(range(10), m):
            G = nx.Graph()
            G.add_nodes_from(range(8))
            G.add_edges_from(edges[i] for i in chosen)
            if nx.number_connected_components(G) != 8 - m:
                continue
            weight = prod(resistance[i] for i in range(10) if i not in chosen)
            if m == 7:
                tau += weight
            else:
                part = nx.node_connected_component(G, 0)
                x = int(p in part) - int(r in part)
                y = int(s in part) - int(t in part)
                u += weight * x * x
                v += weight * y * y
                c += weight * x * y
    return u / tau, v / tau, c / tau


def charts(row):
    index = row["index"]
    edges = base.DATA[index]["edges"]
    inside = [(i, j) for i, j in edges if j < 8]
    t = [Q(2 * j + 5, j + 3) for j in range(10)]
    ends = [next(x for x, y in edges if x < 8 and y == z) for z in range(8, 12)]
    check(ends == row["terminals"], "Endpoints")
    u, v, c = exterior(inside, ends, t)
    d = c * c / (u * v)
    check(str(d) == row["delta"], "Forest cross term")
    rational = F(int(d.p), int(d.q))
    for code, m in [("mass", 0), ("mode1", 1)]:
        check(mode(5, 8, 7, 7, rational, m) == row[code], "Fixed resistance integral")
    inc = base.incidence(edges, list(range(12)))
    tree = []
    for j in range(16):
        if Matrix([inc[k] for k in tree + [j]]).rank() > len(tree):
            tree.append(j)
    sign = -Matrix([inc[k] for k in tree]).det() * (-1) ** sum(
        t - j for j, t in enumerate(tree)
    )
    solve = base.original(index)
    points = []
    for k in (2, 5, 11):
        times = iter(t)
        lengths = [
            next(times) if y < 8 else Q(k + i + 4, k * k + i + 1)
            for i, (x, y) in enumerate(edges)
        ]
        S, T = [
            sum(z for z, (x, y) in zip(lengths, edges) if y in pair)
            for pair in [(8, 9), (10, 11)]
        ]
        den = (S + u) * (T + v) - c * c
        D, Y = solve(lengths)
        a = Y[14, 0] - Y[14, 1]
        b = Y[15, 2]
        l = Y[14, 2]
        r = Y[15, 0] - Y[15, 1]
        check(
            (1 - a) * den == lengths[14] * (T + v)
            and (1 - b) * den == lengths[15] * (S + u),
            "Diagonal",
        )
        check(l * den == lengths[15] * c and r * den == lengths[14] * c, "Off diagonal")
        check(
            str(
                sign
                * D
                * den**8
                / (lengths[14] ** 4 * lengths[15] ** 4 * prod(lengths))
            )
            == row["density"],
            "Volume",
        )
        points.append(list(map(str, [a, b, l, r, D])))
    return dict(
        index=index, forest=list(map(str, [u, v, c])), density_and_flows=digest(points)
    )


@cache
def monic(h, u, p):
    return [
        F((-1) ** (h - j) * comb(h, j) * rise(u + j, h - j), rise(p + h + j - 1, h - j))
        for j in range(h + 1)
    ]


def weighted(i, j, d, N):
    import simultaneous

    p = 8 + i + j + d
    u = 3 + i + d
    v = 3 + j + d

    @cache
    def raw(a, b):
        return sum(
            (-1) ** r
            * comb(d, r)
            * simultaneous.moment(a + d - r, b + d - r, i + r, j + r)
            for r in range(d + 1)
        )

    diagonal = []
    for h, k in product(range(N + 1), repeat=2):
        x, y = monic(h, u, p), monic(k, v, p)
        observation = sum(
            c * t * raw(a, b) for a, c in enumerate(x) for b, t in enumerate(y)
        )
        prediction = F(
            int(h == k) * (-1) ** h * factorial(h), rise(p + h - 1, h)
        ) * prior.marked(i + h, j + h, d)
        check(observation == prediction, (i, j, d, h, k))
        if h == k:
            diagonal.append(str(observation))
    return dict(weight=[i, j, d], count=(N + 1) ** 2, diagonal=diagonal)


def run():
    sys.path[:0] = [str(base.BULK), str(base.ROOT / "code")]
    receipt = json.loads((base.BULK / "coupling.json").read_bytes())
    tests = []
    for x in receipt["checks"]:
        d = F(x["delta"])
        n = x["n"]
        q = n + x["H"]
        u, v = [n + j - 1 for j in x["lengths"]]
        vals = [mode(n, q, u, v, d, k) for k in range(8)]
        check(vals == x["unnormalized_modes"], x)
        tests.append(digest(vals))
    records = [charts(x) for x in receipt["charts"]]
    check(len(records) == 22 and len(tests) == 6, "Test counts")
    slopes = []
    for h in range(13):
        slope = prod(
            F(rise(a, h), rise(a + b, h))
            for a, b in [(1, 4), (1, 5), (2, 4), (2, 5), (3, 4)]
        )
        check(
            slope == F(rise(8, 2 * h), rise(3, h) * rise(5, h)) * prior.cross(h, h),
            "Slope",
        )
        slopes.append(str((-1) ** h * slope))
    check(slopes == receipt["graph0"], "Graph zero")
    weights = [
        weighted(i, j, d, 8)
        for i, j, d in [
            (0, 0, 0),
            (1, 2, 0),
            (2, 1, 2),
            (0, 0, 3),
            (3, 5, 4),
            (7, 3, 0),
        ]
    ]
    return dict(exteriors=records, modes=tests, diagonal=weights, slope_checks=slopes)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, sort_keys=True))

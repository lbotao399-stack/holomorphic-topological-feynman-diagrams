"""All six order-four Wilson terms with three probes and one internal cycle."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from math import factorial, prod
from pathlib import Path
from runpy import run_path

import flint
import networkx as nx

PLANAR = Path(__file__).resolve().parent
sys.path.insert(0, str(PLANAR))
iv = import_module("interval_four")
kite = import_module("interval_kite")
ordinary = run_path(
    str(PLANAR / "../../../../five-d-cs-costello/order-six/k4/period.py")
)
q = F(31, 2)
gs = list(iv.graphset(3, 3))
assert len(gs) == 6


def div(a, b):
    quotient, remainder = divmod(a, b)
    assert not remainder
    return quotient


def mapping(es, probes, ij):
    """Suppress the two ghosts. Place the cut probe on K4 edge 01."""
    whole = es + tuple((x, 5) for x in probes)
    net = nx.Graph(whole)
    anchors = [next(v for v in net[h] if v != 5) if h < 2 else h for h in probes]
    x, y, z = [anchors[idx] for idx in ij]
    corners = {z, 5, x, y}
    assert len(corners) == 4
    chains = []
    for u, v in [(z, 5), (z, x), (z, y), (5, x), (5, y), (x, y)]:
        path = nx.shortest_path(net.subgraph((set(net) - corners) | {u, v}), u, v)
        chains.append(
            tuple(
                next(i for i, e in enumerate(whole) if a in e and b in e)
                for a, b in pairwise(path)
            )
        )
    assert sorted(sum(chains, ())) == list(range(8))
    return tuple(chains)


def determinant(rows):
    d = {0: 1}
    for row in rows:
        e = defaultdict(int)
        for m, t in d.items():
            for j, v in enumerate(row):
                if v and not ((m >> j) & 1):
                    e[m | (1 << j)] += (-1) ** ((m >> (j + 1)).bit_count()) * t * v
        d = e
    return d[(1 << len(rows)) - 1]


def pos(es, p, t):
    _, G, flags, sigma = iv.frame(es, p)
    C = [[int(v) for v in r] for r in G.tolist()]
    M = [[sum(x * y * u for x, y, u in zip(r, s, t)) for r in C] for s in C]
    U = determinant(M)
    inv = [
        [
            (-1) ** (i + j)
            * determinant(
                [
                    [v for k, v in enumerate(row) if k != i]
                    for h, row in enumerate(M)
                    if h != j
                ]
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    # Unit flows from the two ghost vertices 0,1 to ground, projected off cycles.
    E = es + tuple((h, 5) for h in p)

    def current(h):
        path = list(nx.shortest_path(nx.Graph(E), h, 5))
        flow = set(pairwise(path))
        direct = [int(e in flow) - int(e[::-1] in flow) for e in E]
        off = [sum(x * y * u for x, y, u in zip(row, direct, t)) for row in C]
        L = [sum(x * y for x, y in zip(row, off)) for row in inv]
        return [
            v * U - sum(x * y for x, y in zip(col, L))
            for v, col in zip(direct, zip(*C))
        ]

    X = current(0)
    Y = current(1)
    horiz = [[q * v for q, v in zip(row, h)] for h in [X, Y] for row in C]
    values = list(zip(X, Y))
    incoming = [(x * sgn, y * sgn) for x, y in values for sgn in (-1, 1)] + [
        (U, 0),
        (0, U),
    ]

    def bracket(a, b):
        return div(a[0] * b[1] - a[1] * b[0], U)

    areas = [bracket(incoming[i], incoming[j]) for i, j, _ in flags]
    minors = []
    for j in range(8):
        if not C[0][j] or j == 0:
            minors.append(0)
            continue
        m = determinant(
            [[v for h, v in enumerate(row) if h != j and h] for row in horiz]
        )
        minors.append((-1) ** (j - 1) * div(m, U**3))
    S = M[0][0]
    for ij in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        i, j, k = ij
        n = [int(h == i) - int(h == j) for h in [0, 1]]
        d = sum(M[0][u + 1] * weight for u, weight in enumerate(n))
        R = (
            sum(
                M[u + 1][v + 1] * weight * r * S
                for u, weight in enumerate(n)
                for v, r in enumerate(n)
            )
            - d * d
        )
        r = [-x * d + S * (n[0] * y + n[1] * z) for x, y, z in zip(*C)]
        Z = div(sum(x * y * z for x, y, z in zip(C[0], r, minors)), t[0]) * int(sigma)
        A, B, H = [
            bracket(values[5 + h], values[5 + idx])
            for h, idx in ((i, j), (j, k), (k, i))
        ]
        jump = A * (B + H) + 6 * (B**2 + H**2) - 14 * B * H
        yield ij, (U, S, R, r, Z, areas, A, B, H, jump)


@cache
def words():
    return iv.terms(3, 1)


def check(j, t):
    es, p, _ = gs[j]
    sig, areas, C0, K, V, g, _, S0, U0, Y = iv.geom(es, p, t)

    def word(i, j, k):
        poly, den = words()
        vectors = [Y.tolist()[5 + idx] for idx in (i, j, k)]
        return (
            sum(
                v * prod(x**a * y**b for (a, b), (x, y) in zip(idx, vectors))
                for idx, v in poly
            )
            / den
        )

    for ij, (U, S, R, r, Z, factors, A, B, H, jump) in pos(es, p, t):
        i, j, k = ij
        n = iv.Mat([[int(h == i) - int(h == j)] for h in [0, 1]])
        col = V * g * n
        assert S == S0 and U == U0 and R == S * (n.transpose() * g * n)[0, 0]
        assert all(S * col[h, 0] == r[h] for h in range(8))
        det = iv.Mat(
            [[C0[0, h] * col[h, 0] for h in range(1, 8)]] + [row[1:] for row in K]
        ).det()
        direct = word(i, j, k) - word(j, i, k)
        assert direct == word(k, i, j) - word(k, j, i)
        assert direct * 4320 * U**5 == A**3 * jump
        assert prod(factors) == areas * U**5
        assert t[0] * Z == sig * det * S * U**3
        assert det and areas and direct


def support(alpha):
    f, a, b, c, h, e = alpha
    return (
        all(x > 0 for x in alpha)
        and max(a, b, e) < q + 1
        and max(c, h, f) < q
        and min(f + a + c, f + b + h, c + h + e) > q
        and a + b + e > q + 1
        and sum(alpha) == 3 * q + 1
    )


def collect(j):
    es, p, aut = gs[j]
    ctx = flint.fmpz_mpoly_ctx.get(tuple("abcdefgh"))
    t = ctx.gens()
    result = Counter()
    for ij, (U, S, R, r, Z, areas, A, B, H, jump) in pos(es, p, t):
        chains = mapping(es, p, ij)
        assert R == U.derivative(5 + ij[-1])
        assert S == sum(t[k] for v in [1, 2, 5] for k in chains[v])
        pol = prod(areas) * Z * A**3 * jump
        assert pol.total_degree() == 39

        local = Counter()
        for powers, v in pol.terms():
            ex = tuple(map(int, powers))
            m = [sum(ex[k] + 1 for k in block) for block in chains]
            f, a, b, c, h, e = m
            a, b, c, h = min((a, b, c, h), (b, a, h, c))
            alpha = (f, a, b, c, h, e)
            local[alpha] += int(v) * prod(factorial(w) for w in ex)
        for (f, a, b, c, h, e), z in local.items():
            if z:
                assert support((f + F(1, 2), a, b, c, h, e)), (f, a, b, c, h, e)
                result[(f, a, b, c, h, e)] += z * (2 // aut)
        print("graph tie polynomials scalars", j, ij, len(pol), len(local), flush=True)
    return {k: v for k, v in result.items() if v}


def lower(key):
    """Choose an ordinary convergent period whose ring sum checks key."""
    for j in (1, 2, 5):
        p = list(key)
        p[j] -= 1
        f, a, b, c, h, e = p
        f += F(1, 2)
        if (
            min(p) > 0
            and max(a, b, c, h, e) < q
            and min(f + a + c, f + b + h, c + h + e, a + b + e) > q
        ):
            return tuple(p)
    raise AssertionError(key)


def control(key):
    f, a, b, c, h, e = key
    standard = ordinary["period"]((f + F(1, 2), a, b, c, h, e), q)
    values = []
    for j in (1, 2, 5):
        p = list(key)
        p[j] += 1
        assert support((f + F(1, 2), *p[1:]))
        values.append(kite.mixed(31, *p[1:]))
    assert tuple(map(sum, zip(*values))) == standard


def integrate(groups):
    val = [[F(), F()] for _ in groups]
    indices = set().union(*groups)
    checked = 0
    for f in sorted({x[0] for x in indices}):
        selected = sorted(x for x in indices if x[0] == f)
        for key in selected:
            p = kite.mixed(31, *key[1:])
            scale = (
                prod(factorial(w - 1) for w in key[1:]) * kite.gamma(f) / kite.gamma(15)
            )
            z = 1 / (scale * factorial(14) * 2 * 4 * 4320)
            for j, entry in enumerate(groups):
                if key in entry:
                    for idx, v in enumerate(p):
                        val[j][idx] += v * z * entry[key]
        controls = sorted({lower(k) for k in selected})
        for k in controls:
            control(k)
        checked += len(controls)
        print(
            "cut exponent, scalar count, ring checks",
            f,
            len(selected),
            len(controls),
            flush=True,
        )
        kite.solve.cache_clear()
        ordinary["_calculator"].cache_clear()
    print("mixed periods", len(indices), "ordinary controls", checked)
    for j, p in enumerate(val):
        print("graph", j, *p)
    x, y = map(sum, zip(*val))
    print("eta4", x, y)
    print("s6V2", x * 1536**2, y * 1536**2)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    groups = []
    for j in range(6):
        check(j, [3, 5, 7, 11, 13, 17, 19, 23])
        check(j, [29, 13, 31, 7, 11, 23, 37, 41])
        groups.append(collect(j))
    assert groups[2] == groups[4] and groups[3] == groups[5]
    print("36 folded jumps, ghost exchanges equal")
    integrate(groups)


if __name__ == "__main__":
    main()

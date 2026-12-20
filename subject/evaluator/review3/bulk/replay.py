"""Compare the production bulk API against independent rational controls."""

import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

import controls as c

ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT / "subject/evaluator"), str(ROOT / "code")]

from evaluate import UnsupportedCase, cost_estimate, evaluate
from htk.bulk_fourier_boundary import (
    ExactFourierBoundary,
    FourierBoundaryBudgetExceeded,
)
from htk.bulk_series import BulkSeriesBudgetExceeded
from htk.g_kernel import _sample
from htk.g_period import GPeriod
from htk.graph import Graph

THETA = [(0, 1), (1, 3), (0, 2), (2, 3), (0, 3)]
B3 = [(0, 1)] * 3
K4 = list(combinations(range(4), 2))
K33 = [(i, j) for i in range(3) for j in range(3, 6)]
PI = c.pi()


def graph(edges):
    return Graph(1 + max(max(e) for e in edges), edges)


def rejected(exc, f, *a, **kw):
    try:
        f(*a, **kw)
    except exc:
        return
    raise AssertionError(f"Expected {exc.__name__}")


def contains(pair, coefficient, exponent, width):
    left, right = sorted(coefficient * v**exponent for v in PI)
    lo, hi = pair
    assert lo <= left <= right <= hi and hi - lo <= width


def analytic():
    width = F(1, 2**30)
    count = 0
    for h in range(1, 5):
        edges = [(i, (i + 1) % (h + 1)) for i in range(h + 1)]
        lam = [[F((i + 1) ** j, i + 2) for j in range(h)] for i in range(h)]
        for word in [[], [(h, 0)], [(0, h - 1), (h, 0), (0, h - 1)]]:
            args = {
                "edges": edges,
                "H": h,
                "T": 0,
                "lam": lam,
                "method": "g-series",
                "word": word,
            }
            ans = c.polygon(lam, word)
            expected = comb(h + len(word), h)
            bound = cost_estimate(**args, level=0)["bound"]
            assert bound["samples"] == expected
            got = evaluate(**args, width=width, max_cells=expected)
            assert got.interval == (ans, ans)
            count += 1
    print("polygon Dirichlet moments and exact sample counts", count)
    for h, lam in [
        (1, [[F(2, 3)], [F(-3, 4)], [F(5, 6)]]),
        (2, [[F(2), F(1)], [F(3), F(-2)], [F(-1), F(2)]]),
    ]:
        t = 2 - h
        full = lam + [[-sum(col) for col in zip(*lam, strict=True)]]
        count = 0
        for word in [[], [(4, 0)], [(0, 0), (1, h - 1)], [(2, 0), (2, 0)]]:
            ans = c.theta(lam, word)
            for altered in (False, True):
                edges, rows, slots, value = THETA, lam, word, ans
                if altered:
                    # Odd edge permutation, odd vertex permutation, reversed edge 0.
                    order = [1, 0, 2, 3, 4]
                    labels = [3, 1, 2, 0]
                    edges = [
                        tuple(labels[v] for v in THETA[j][:: -1 if j == 0 else 1])
                        for j in order
                    ]
                    rows = [full[i] for i in labels]
                    slots = [(order.index(e), i) for e, i in word]
                    value *= (-1) ** (1 + sum(e == 0 for e, _ in word))
                opts = {
                    "edges": edges,
                    "H": h,
                    "T": t,
                    "lam": rows,
                    "word": slots,
                    "method": "g-series",
                    "kappa": {0: [F(7, 11)]} if altered and t else None,
                }
                r = evaluate(**opts)
                level = r.series.required_order(width)
                assert 2 * r.series.error_bound(level) <= width
                assert not level or 2 * r.series.error_bound(level - 1) > width
                bound = cost_estimate(**opts, level=level)["bound"]
                samples = bound["samples"]
                actual = samples + (level + 1) * (r.series.cells - samples)
                assert actual <= bound["series_cells"]
                if actual > samples:
                    rejected(
                        BulkSeriesBudgetExceeded, r.enclose, width, max_cells=actual - 1
                    )
                contains(r.enclose(width, max_cells=actual), value, t, width)
                count += 1
        print("theta signed moments, local Fourier and budgets", (h, t), count)
    for n in [2, 4, 6]:
        edges = [(0, 1)] * (n + 1)
        k = evaluate(edges, 0, 1, None, method="g-series").series
        level = {2: 20, 4: 25, 6: 30}[n]
        term = k.interval(level)
        assert len(k._periods) == 1
        weight, period = k._periods[0]
        assert weight == F(prod(range(1, n, 2)), 2 ** (n // 2))
        assert period.a == n // 2 and period.b == F(1, 2)
        contains((term.lower, term.upper), 1, n // 2, F(1, 1024))
        print(
            "banana",
            n,
            "loops, coefficient",
            weight,
            "level",
            level,
            "target pi^",
            n // 2,
        )


def scalar():
    # Includes nonsymmetric integral and half-integral poles on non-SP graphs.
    count = 0
    for edges, q, powers, level in (
        (B3, F(3, 2), [1] * 3, 6),
        (THETA, F(7, 2), [1, 2, 2, 1, 1], 3),
        (K4, F(2), [1] * 6, 2),
        (K4 + [(0, 1)], F(5, 2), [1, 1, 1, 2, 2, 1, 2], 1),
    ):
        assert c.converges(edges, q, powers)
        for pivot in sorted({0, len(edges) - 1}):
            p = GPeriod.build(graph(edges), q, powers, pivot)
            raw = c.coefficients(edges, q, powers, pivot, (p.scale_a, p.scale_b), level)
            assert p.prefix(level) == raw
            assert all(
                (x * p.denominator(i)).denominator == 1 for i, x in enumerate(raw)
            )
            assert p.accelerated(raw) == c.accelerate(raw, p.radius_parameter, q)
            count += len(raw)
            print(
                "direct binomial and composition",
                len(edges),
                q,
                pivot,
                "c0,c1",
                *raw[:2],
            )
    print("direct coefficients and transformed coefficients", count, count)
    accepts = rejects = 0
    for edges in (
        B3,
        THETA,
        [(0, 1), (0, 1), (1, 2), (1, 2)],
        [(0, 1)] * 3 + [(1, 2)],
        [(0, 1), (1, 2), (2, 0), (1, 2)],
    ):
        g = graph(edges)
        for q in [F(3, 2), F(2), F(5, 2), F(3), F(7, 2), F(4)]:
            for powers in product(range(1, (int(2 * q) + 1) // 2), repeat=len(edges)):
                if sum(powers) != g.loops * q:
                    continue
                valid = c.converges(edges, q, powers)
                for pivot in range(g.ne):
                    try:
                        GPeriod.build(g, q, powers, pivot)
                        assert valid
                        accepts += 1
                    except ValueError:
                        assert not valid
                        rejects += 1
    assert accepts and rejects
    print("proper-subset test versus all pivots, accepted, rejected", accepts, rejects)


def wheel(n):
    return (
        [(i, (i + 1) % n) for i in range(n)]
        + [(i, n) for i in range(1, n)]
        + [(0, n + 1), (n + 1, n)]
    )


def pointwise():
    count = 0
    for edges, h, t in [
        (B3, 0, 1),
        (THETA, 1, 1),
        (THETA, 0, 2),
        (THETA, 2, 0),
        (K33, 1, 1),
        (K33, 2, 0),
        (K33, 0, 2),
        (wheel(4), 1, 1),
        (wheel(6), 1, 1),
    ]:
        g = graph(edges)
        times = [F(j + 3, j + 1) for j in range(g.ne)]
        rows = range(g.nv - 1)
        lam = [[F((i + 2) ** (j + 1), i + j + 1) for j in range(h)] for i in rows]
        real = [[F((i + 3) ** (j + 1), i + j + 1) for j in range(t)] for i in rows]
        word = [(0, 0), (g.ne - 1, h - 1)] if h else []
        p, u, _ = c.direct(edges, times, lam, [[0] * t for _ in rows], word)
        if t == 2:
            assert p == 0
        else:
            k = (1 if h else g.loops // 2) if t else 0
            sample = _sample(g, times, lam, t, word, g.cycle_matrix())
            assert p and p * u ** (g.loops + len(word) - k) == sample
        count += 1
        if t:
            a, u, energy = c.direct(edges, times, lam, real, word, stripped=True)
            ref = a / u ** (h + t // 2), u if t % 2 else F(1), energy
            obj = ExactFourierBoundary(
                g, lam, real, H=h, T=t, cutoffs=(1, 2), word=word, method="circuit"
            )
            for e in {1, g.ne - 1}:
                assert obj.point_data(times, marked=e) == ref
                count += 1
    print(
        "rooted Green function, exterior products and marked Fourier cofactors", count
    )
    for n in (4, 6):
        edges = wheel(n)
        lam = [[i + 1] for i in range(n + 1)]
        nodes = {}
        for x in range(1, n + 2):
            times = [x] + [2 * j + 3 for j in range(1, len(edges))]
            p, u, _ = c.direct(edges, times, lam, [[0]] * (n + 1), [])
            nodes[x] = p * u ** (n - 1)
            if x == 1:
                first = u
            elif x == 2:
                root = 1 - first / (u - first)

        def polynomial(point, n=n, nodes=nodes):
            return sum(
                nodes[i] * prod((F(point) - j) / (i - j) for j in range(1, n) if j != i)
                for i in range(1, n)
            )

        assert polynomial(n) == nodes[n] and polynomial(n + 1) == nodes[n + 1]
        assert polynomial(root)
        print("wheel", n, "root", root, "reduced numerator", polynomial(root))


def boundary():
    for limit, lower in [(14, F(1, 2)), (None, F(0))]:
        width = F(1, 8)
        for k in [F(1, 2), F(-1, 2)]:
            a, b = c.bigon(2, lower, abs(k))
            if k < 0:
                a, b = -b, -a
            opts = {
                "edges": [(0, 1), (1, 0)],
                "H": 0,
                "T": 1,
                "lam": None,
                "kappa": [[k]],
                "cutoffs": (2, limit),
                "width": width,
            }
            got = evaluate(**opts)
            lo, hi = got.interval
            receipt = got.evidence["enclosure"]
            bound = cost_estimate(**opts, level=receipt["level"])["bound"]
            assert lo <= a < b <= hi and hi - lo <= width
            assert got.phase_power == 1 and bound["cells"] == receipt["cells"]
            rejected(
                FourierBoundaryBudgetExceeded,
                got.enclose,
                width,
                max_cells=bound["cells"] - 1,
            )
            print("bigon", limit, "k", k, "cells", bound["cells"], "phase i")
    same = evaluate([(0, 1), (1, 0)], 0, 1, None, cutoffs=(2, 2), width=F(1, 100))
    assert same.interval == (0, 0)
    large = evaluate([(0, 1)] * 21, 0, 1, None, method="g-series")
    rejected(BulkSeriesBudgetExceeded, large.enclose, 1, max_cells=25)
    invalid = [(0, 1)] * 3 + [(1, 2), (2, 3)]
    for api in evaluate, cost_estimate:
        rejected(
            UnsupportedCase,
            api,
            invalid,
            1,
            1,
            [[2]] * 3,
            method="g-series",
            kappa=[[1]] * 3,
        )
        rejected(
            ValueError, api, THETA, 1, 1, [[2]] * 3, method="g-series", cutoffs=(1, 4)
        )
    print(
        "equal cutoffs, 21-chain guard, inadmissible Fourier and incompatible cutoffs"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    scalar()
    pointwise()
    analytic()
    boundary()
    print("PASS")

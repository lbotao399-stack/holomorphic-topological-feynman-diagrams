"""Compare endpoint transfer with all induced subsets and both D=1 closed forms."""

import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
from pathlib import Path
from random import Random

ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT / "subject/evaluator"), str(ROOT / "code")]

from evaluate import cost_estimate, evaluate
from htk.bulk_kernels import _check_admissible, evaluate_bulk
from htk.graph import Graph


def direct(nv, edges, d):
    masks = [(1 << i) | (1 << j) for i, j in edges]
    return all(
        (d - 1) * sum(e & s == e for e in masks) <= d * s.bit_count() - d - 1
        for s in range(1 << nv)
        if s.bit_count() > 1
    )


def check(nv, edges, d):
    try:
        _check_admissible(Graph(nv, edges), d)
        got = True
    except ValueError:
        got = False
    assert direct(nv, edges, d) == got
    return int(got)


def capacity():
    rng = Random(20261220)
    good, count = 0, 0
    for nv in range(2, 6):
        pairs = list(combinations(range(nv), 2))
        for choose in product([False, True], repeat=len(pairs)):
            edges = [p for p, k in zip(pairs, choose, strict=True) if k]
            rng.shuffle(edges)
            edges = [(v, u) if rng.randrange(2) else (u, v) for u, v in edges]
            for d in range(2, 7):
                good += check(nv, edges, d)
                count += 1
            if edges:
                assert not check(nv, edges + [edges[0][::-1]], 2)
                count += 1
    print(
        "all simple graphs through five vertices, D=2..6 and duplicates",
        count,
        "accepted",
        good,
    )
    count = good = 0
    for nv in range(6, 11):
        pairs = list(combinations(range(nv), 2))
        for d in range(2, 6):
            max_count = (d * nv - d - 1) // (d - 1)
            for k in range(20):
                edges = rng.sample(pairs, max_count - k % 3)
                good += check(nv, edges, d)
                count += 1
    print("seeded larger graphs", count, "accepted", good)
    edges = (
        [(i, (i + 1) % 12) for i in range(12)]
        + [(i, 12) for i in range(1, 12)]
        + [(0, 13), (13, 12)]
    )
    assert check(14, edges, 2) and not check(14, [*edges[:-1], edges[0]], 2)
    for data in [(edges, 1, [[1]] * 13), ([(0, 1)] * 21, 0, None)]:
        args = (data[0], data[1], 1, data[2])
        for meth in ("series", "boundary"):
            opts = {"method": meth, "cutoffs": (1, 2) if meth == "boundary" else None}
            r = evaluate(*args, **opts)
            assert (
                r.kind == "series" and cost_estimate(*args, **opts)["route"] == r.method
            )
    print("large wheel and 21-edge banana, circuit and finite-cutoff construction")


def closed():
    count = 0
    for n in [1, 2, 3, 4, 5, 6, 20, 21, 100, 101]:
        for rev in [set(), {0}, {n}, {0, 1, n}]:
            edges = [(1, 0) if i in rev else (0, 1) for i in range(n + 1)]
            sign = (-1) ** len(rev)
            for h, t in [(1, 0), (0, 1)]:
                lam = [[F(-3, 4)]] if h else None
                word = [(0, 0), (0, 0), (n, 0)] if h else []
                if h:
                    # Sequential conditional beta moments on the conductance simplex.
                    val = F(sign, factorial(n))
                    for j, (e, _) in enumerate(word):
                        mult = 1 + word[:j].count((e, 0))
                        val *= (-1) ** int(e in rev) * lam[0][0] * mult / (n + 1 + j)
                    expected = {"1": val * lam[0][0] ** n}
                else:
                    expected = {} if n % 2 else {f"pi^{n // 2}": F(sign)}
                for method in ("auto", "exact"):
                    opts = {
                        "word": word,
                        "method": method,
                        "rss_limit": None,
                        "kappa": [[F(5, 9)]] if t else None,
                    }
                    r = evaluate(edges, h, t, lam, **opts)
                    assert r.value == expected and r.kind == "exact"
                    assert cost_estimate(edges, h, t, lam, **opts)["route"] == r.method
                    count += 1
    print("two vertices, orientation, repeated word, nonzero Fourier", count)
    count = 0
    for h, t in [(0, 1), (1, 0), (1, 1), (2, 1), (3, 0), (2, 2)]:
        for e in [(0, 1), (1, 0)]:
            source = [[F(-2, 3)] * h] if h else None
            word = [(0, 0)] * 3 if h else []
            sign = (-1) ** ((h + t + len(word)) * int(e[0] == 1))
            expected = {"1": sign * F(-2, 3) ** len(word)}
            direct_value = evaluate_bulk(Graph(2, [e]), source, H=h, T=t, word=word)
            assert dict(direct_value.coefficients) == expected
            assert evaluate([e], h, t, source, word=word).value == expected
            count += 1
    print("tree orientation in htk and dispatcher", count)


def tree_cutoffs():
    count = 0
    eps, width = F(3, 7), F(1, 2**40)
    for h, t in [(0, 1), (0, 2), (1, 1), (1, 2), (2, 1), (2, 3)]:
        lam = [[F(-2 - i, 3) for i in range(h)]] if h else None
        for edge in [(0, 1), (1, 0)]:
            for word in [[], [(0, 0)] * 3, [(0, 0), (0, h - 1)]] if h else [[]]:
                sign = (-1) ** (edge[0] * (h + t + len(word)))
                amplitude = F(sign)
                for _, i in word:
                    amplitude *= lam[0][i]
                for k in [F(0), F(-1, 4)]:
                    momenta = [[k * (i + 1) for i in range(t)]]
                    energy = eps * sum(x * x for x in momenta[0])
                    assert 0 <= energy <= 1
                    partial = sum((-energy) ** i / factorial(i) for i in range(27))
                    a, b = sorted(
                        amplitude * x
                        for x in (partial, partial - energy**27 / factorial(27))
                    )
                    for limit in (eps, 2, None):
                        args = ([edge], h, t, lam)
                        opts = {
                            "kappa": momenta,
                            "cutoffs": (eps, limit),
                            "width": width,
                            "word": word,
                        }
                        r = evaluate(*args, **opts, max_cells=1)
                        lo, hi = r.interval
                        assert lo <= a <= b <= hi and hi - lo <= width
                        assert r.phase_power == 0 and r.series.tail_bound(eps) == 0
                        assert r.series.point_data([eps]) == (
                            amplitude / eps,
                            1,
                            energy,
                        )
                        assert (
                            cost_estimate(*args, **opts, level=4)["bound"]["cells"] == 1
                        )
                        count += 1
    print("single-edge cutoff, exact Gaussian sandwich and one-cell budget", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    capacity()
    closed()
    tree_cutoffs()
    print("PASS")

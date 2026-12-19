"""Cross-check pole order, Newton support and signed integrated kernels."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import sys

from check_g import pi

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "evaluator"))
from evaluate import Graph, evaluate, cost_estimate, UnsupportedCase  # noqa: E402
from htk import brute  # noqa: E402
from htk.bulk_series import BulkSeriesBudgetExceeded  # noqa: E402
from htk.g_kernel import _chain_weights, _indices, _sample, cost_bound  # noqa: E402
from htk.graph import banana, polygon, theta  # noqa: E402
from htk.series import series_chains  # noqa: E402
from htk.topological_polynomial import BulkPolynomial  # noqa: E402


def wheel(n):
    # Subdivide one spoke. The rim is oriented cyclically.
    return Graph(
        n + 2,
        [(i, (i + 1) % n) for i in range(n)]
        + [(i, n) for i in range(1, n)]
        + [(0, n + 1), (n + 1, n)],
    )


def pole(g):
    n = g.loops
    c = g.cycle_matrix()
    lam = [[i + 1] for i in range(g.nv - 1)]
    times = [F(2 * i + 3) for i in range(g.ne)]

    def u(x):
        return brute.symanzik_U(g, [x] + times[1:], c)

    zero = u(0) / (u(0) - u(1))
    assert u(zero) == 0

    def val(x):
        t = [x] + times[1:]
        return _sample(g, t, lam, 1, [], c)

    point = brute.density(g, times, lam, T=1, check_basic=True)
    assert point.radicand == u(3)
    assert point.coeff * u(3) ** n == val(3)
    data = {i: val(i) for i in range(1, n)}

    def interpolate(x):
        return sum(
            v * prod((F(x) - j) / (i - j) for j in data if j != i)
            for i, v in data.items()
        )

    assert all(interpolate(i) == val(i) for i in (n, n + 1))
    assert interpolate(zero)
    print("pole", n, "root", zero, "numerator", interpolate(zero))


def compare_polynomial(g, h, t, word):
    lam = [[(i + 1) ** (j + 1) for j in range(h)] for i in range(g.nv - 1)]
    poly = BulkPolynomial(g, lam, H=h, T=t)
    coeffs, q = poly.coefficients(word)
    assert coeffs
    chains = series_chains(g)
    ref = Counter()
    for powers, d in coeffs.items():
        a = tuple(sum(1 + powers[e] for e in c.edges) for c in chains)
        ref[a] += sum(d.values()) * F(
            prod(map(factorial, powers)), prod(factorial(i - 1) for i in a)
        )
    ref = {a: v for a, v in ref.items() if v}
    b = cost_bound(g, t, len(word))
    deg = b["numerator_degree"]
    assert q == g.loops + h + F(t, 2) + len(word) - b["removed_kirchhoff_powers"]
    assert len(set(_indices(g.ne, deg, chains, b["chain_degree_max"]))) == b["samples"]
    got = _chain_weights(g, chains, lam, t, word, deg)
    assert ref == got and len(got) <= b["periods"]
    print(
        "polynomial",
        h,
        t,
        g.loops,
        len(word),
        "samples",
        b["samples"],
        "weights",
        len(got),
    )


def compare_exact(g, h, t, word, lam=None):
    if lam is None and h:
        lam = [[F((i + 2) ** j, 3 + i + j) for j in range(h)] for i in range(g.nv - 1)]
    kappa = {0: [F(-3, 7)]} if t == 1 else None
    width = F(1, 2**24)
    kw = dict(kappa=kappa, word=word)
    ref = evaluate(g, h, t, lam, method="exact", **kw).value
    r = evaluate(g, h, t, lam, method="g-series", **kw)
    series = r.series
    assert r.kind == "series" and series._periods is None
    lo, hi = r.enclose(width)
    level = r.evidence["enclosure"]["order"]
    b = cost_estimate(g, h, t, lam, method="g-series", level=level, **kw)["bound"]
    assert b["series_cells"] >= series.cells and hi - lo <= width
    expected = []
    for x in pi():
        expected.append(
            sum(
                c * (1 if label == "1" else x ** int(label.split("^")[1]))
                for label, c in ref.items()
            )
        )
    assert lo <= min(expected) <= max(expected) <= hi
    assert not level or 2 * series.error_bound(level - 1) > width
    assert series.interval(level).lower == lo
    print(
        "kernel",
        h,
        t,
        g.loops,
        len(word),
        "samples",
        b["samples"],
        "level",
        level,
        "exact",
        ref,
    )


def rejects(exc, fn):
    try:
        fn()
    except exc:
        return
    raise AssertionError(exc)


def check():
    for n in (4, 6):
        pole(wheel(n))
    k = Graph(5, list(combinations(range(4), 2))[1:] + [(0, 4), (4, 1)])
    tri = theta(2, 2, 1)[0]
    compare_polynomial(k, 2, 0, [(0, 0)])
    compare_polynomial(tri, 1, 1, [(0, 0), (1, 0)])
    compare_polynomial(tri, 2, 0, [(2, 0), (3, 1)])
    compare_exact(polygon(5), 4, 0, [(0, 1), (0, 1), (4, 3)])
    compare_exact(banana(3), 0, 1, [])
    compare_exact(banana(5), 0, 1, [])
    compare_exact(tri, 1, 1, [])
    compare_exact(tri, 1, 1, [(0, 0), (1, 0)])
    compare_exact(tri.reverse_edges([1, 3]), 2, 0, [(0, 0), (3, 1)])
    compare_exact(theta(3, 2, 2)[0], 2, 1, [(1, 1)])
    compare_exact(tri, 1, 1, [], {0: [3]})
    for g, h, t, lam in [(polygon(3), 1, 1, [[1], [2]]), (tri, 0, 2, None)]:
        assert evaluate(g, h, t, lam, method="g-series").value == {}
    assert evaluate([(1, 0)], 1, 0, [[1]], method="g-series").value == {"1": -1}
    big = wheel(12)
    r = evaluate(big, 1, 1, {0: [2]}, method="g-series")
    assert r.series.bound["core_edges"] > 20
    rejects(BulkSeriesBudgetExceeded, lambda: r.enclose(1, max_cells=20))
    assert r.series._periods is None
    ker = evaluate(tri, 1, 1, [[1], [1], [1]], method="g-series").series
    for cap in (1, 3):
        rejects(BulkSeriesBudgetExceeded, lambda: ker.interval(4, max_cells=cap))
    assert ker.interval(4, max_cells=11).order == 4
    rejects(ValueError, lambda: ker.interval(-1))
    rejects(ValueError, lambda: ker.enclose(0))
    bad = Graph(4, [(0, 1)] * 3 + [(1, 2), (2, 3)])
    for api in (cost_estimate, evaluate):
        assert api(bad, 1, 1, {0: [1]}, method="g-series") is not None
        rejects(
            UnsupportedCase,
            lambda: api(bad, 1, 1, {0: [1]}, kappa={0: [2]}, method="g-series"),
        )
        rejects(
            ValueError,
            lambda: api(tri, 1, 1, {0: [1]}, method="g-series", cutoffs=(1, 2)),
        )
    print(
        "tree, parity, sparsity, Fourier, heat cutoff, 12-loop guard and resumable budgets passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()

"""Grounded four-vertex determinant. Output coefficients of pi^2 and pi^4."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path
import sys, json
from hashlib import sha256
import importlib.util

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "circuit-general" / "cores"))
import odd_three_point as tri
from halfq import gamma

sys.path.pop(0)
_spec = importlib.util.spec_from_file_location(
    "triangle_control", HERE.parents[1] / "k4" / "period.py"
)
k4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(k4)
Q = F(11, 2)


@cache
def options(edges):
    v = sorted({i for e in edges for i in e})
    assert len(v) == 5 and not any(i >= j for i, j in edges) and len(set(edges)) == len(edges)
    panels = []
    for i, j in combinations(v, 2):
        if (i, j) in edges:
            continue
        anch = tuple(t for t in v if t not in (i, j))
        idx = {tuple(sorted(e)): k for k, e in enumerate(edges)}

        def lookup(x, y):
            return idx.get(tuple(sorted((x, y))))

        stars = tuple(tuple(lookup(x, t) for t in anch) for x in (i, j))
        ds = tuple(lookup(*a) for a in combinations(anch, 2))
        panels.append((stars, ds))
    assert panels
    return tuple(sorted(panels, key=lambda r: -sum(x.count(None) for x in r[0])))


@cache
def margins(edges):
    v = sorted({i for e in edges for i in e})
    return tuple(
        (tuple(i for i, (x, y) in enumerate(edges) if x in S and y in S), len(S) - 1)
        for k in range(2, 5)
        for S in combinations(v, k)
    )


@cache
def panel(s, q):
    if not min(s):
        assert s.count(0) == 1 and sum(s) > q
        i = s.index(0)
        ex = int(2 * (q - sum(s)))
        val = (
            prod(gamma(q - a)[0] for a in s if a)
            * gamma(sum(s) - q)[0]
            / gamma(2 * q - sum(s))[0]
        )
        return {(ex if i == 1 else 0, ex if i == 0 else 0, 0): val}
    return tri._unit_star(s, q)


@cache
def evaluate(s, t, d, q):
    terms = tri._multiply(panel(s, q), panel(t, q))
    factor = prod(gamma(a)[0] for a in d if a)
    x, y = F(0), F(0)
    for (a, b, c), v in terms.items():
        u, w = tri._with_measure(a - 2 * d[1], b - 2 * d[2], c, q)
        x += v * u
        y += v * w
    return factor * x, factor * y


def period(edges, alpha, q=Q, choice=0):
    edges = tuple(map(tuple, edges))
    alpha = tuple(alpha)
    assert len(edges) == len(alpha) and all(type(a) is int and a > 0 for a in alpha)
    assert sum(alpha) == 4 * q
    assert all(sum(alpha[i] for i in I) < q * r for I, r in margins(edges)), (edges, alpha)
    stars, d = options(edges)[choice]

    def fill(ix):
        return tuple(0 if i is None else alpha[i] for i in ix)

    s, t = sorted(map(fill, stars))
    return evaluate(s, t, fill(d), q)


def alternate(edges, alpha, q=Q):
    """Translate one of the three anchors to zero and invert the three free vertices."""
    stars, d = options(edges)[0]
    s, t = (tuple(0 if i is None else alpha[i] for i in ix) for ix in stars)
    direct = tuple(0 if i is None else alpha[i] for i in d)
    # Anchor labels 0,1,2 and one new anchor 3, formerly infinity.
    a = dict(zip(combinations(range(3), 2), direct))
    for i in range(3):
        a[i, 3] = (
            int(2 * q)
            - s[i]
            - t[i]
            - sum(c for (j, k), c in a.items() if k != 3 and i in (j, k))
        )
    norm = prod(gamma(x)[0] for x in alpha)
    for omit in range(3):
        selected = [i for i in range(4) if i != omit]

        def transform(row):
            aug = (*row, int(2 * q) - sum(row))
            return tuple(aug[i] for i in selected)

        u, v = transform(s), transform(t)
        dnew = tuple(a[p] for p in combinations(selected, 2))
        assert all(min(r) >= 0 and max(r) < q and sum(r) > q for r in (u, v))
        assert max(dnew) < q and sum(u) + sum(v) + sum(dnew) == 4 * q
        m = norm / prod(gamma(x)[0] for x in u + v if x)
        poly = tri._multiply(panel(u, q), panel(v, q))
        x, y = F(0), F(0)
        for (j, k, h), c in poly.items():
            r, l = tri._with_measure(j - 2 * dnew[1], k - 2 * dnew[2], h, q)
            x += r * c
            y += l * c
        yield m * x, m * y


def twoleg(edges, alpha, q=Q):
    # Edge contraction at an interior bivalent site, then the complementary K4.
    vertices = sorted(set(i for e in edges for i in e))
    v = next(i for i in vertices if sum(i in e for e in edges) == 2)
    a, b = (x for e, x in zip(edges, alpha) if v in e)
    merged = tuple(sorted(j for e in edges if v in e for j in e if j != v))
    rest = {e: x for e, x in zip(edges, alpha) if v not in e}
    c = rest[merged]
    factor = gamma(q - a)[0] * gamma(q - b)[0] / gamma(2 * q - a - b)[0]
    factor *= gamma(c)[0] * gamma(a + b - q)[0] / gamma(c + a + b - q)[0]
    rest[merged] += a + b - q
    vv = set(vertices) - {v}
    powers = tuple(rest[tuple(sorted(vv - set(e)))] for e in combinations(sorted(vv), 2))
    return tuple(factor * z for z in k4.period(powers, q))


def replay():
    total = [F(0), F(0)]
    result = []
    for line in (HERE / "polys.jsonl").read_text().splitlines():
        g, rows = json.loads(line)
        edges = tuple(map(tuple, g))
        subtotal = [F(0), F(0)]
        digest = sha256()
        inversions = two_checks = 0
        least = None
        for alpha, c in rows:
            v = period(edges, alpha)
            digest.update((str((alpha, v)) + "\n").encode())
            for other in alternate(edges, alpha):
                assert v == other, (edges, alpha, v, other)
                inversions += 1
            if len(g) == 8:
                assert v == twoleg(edges, alpha)
                two_checks += 1
            for i in (0, 1):
                subtotal[i] += F(c) * v[i]
            # An alternating-series bound for pi squared.
            z = v[0] + v[1] * (LO if v[1] > 0 else HI)
            assert z > 0
            least = z if least is None or z < least else least
        for i in (0, 1):
            total[i] += subtotal[i]
        result.append(
            dict(
                edges=g,
                rows=len(rows),
                inversions=inversions,
                k4_controls=two_checks,
                min_floor_1e20=int(least * 10**20),
                sha256=digest.hexdigest(),
                value=list(map(str, subtotal)),
            )
        )
    return dict(groups=result, total=list(map(str, total)))


def pi_sq(n):
    return (
        4
        * sum(
            F((-1) ** j, 2 * j + 1) * (F(1, 2 ** (2 * j + 1)) + F(1, 3 ** (2 * j + 1)))
            for j in range(n)
        )
    ) ** 2


LO, HI = map(pi_sq, (42, 43))
if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))

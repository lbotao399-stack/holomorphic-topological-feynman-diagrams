"""Replays for pure_all.md. Python with SymPy and python-flint."""

from functools import lru_cache
from itertools import product
from pathlib import Path
import json
import runpy

from flint import fmpq
import sympy as sp

D = runpy.run_path(
    str(Path(__file__).resolve().parents[3] / "notes/reviews/2026-12-13-d4lift.py")
)


def identities():
    x, y, w, u, v, a, T = sp.symbols("x y w u v a T")
    xi, eta, sig = x - T / 2, y - T / 2, (u + v) / 2
    F = sp.Function("F")
    dx = lambda f: f.subs(x, x + a) - f
    xy = lambda f: sp.expand(dx(f).subs(y, y + a) - dx(f))

    def op(f):
        return sp.expand(
            u * (f.subs({x: x + a, w: w + v * a}, simultaneous=True) - f.subs(x, x + a))
            + v * (f.subs(w, w - u * a) - f)
        )

    K = (-(w**2) / 2 + sig * w * xi) * F(x) / (u * v)
    H = (xi**2 * F(y) - eta**2 * F(x)) / 2
    assert sp.expand(op(K) - (-w + sig * xi + u * a / 2) * a * dx(F(x))) == 0
    assert (
        sp.expand(
            xy(H) - a * ((xi + a / 2) * dx(F(x)).subs(x, y) - (eta + a / 2) * dx(F(x)))
        )
        == 0
    )
    assert sp.expand(op(w * F(x)) - u * v * a * dx(F(x))) == 0
    assert (
        sp.expand(xy(y * F(x) - x * F(y)) - a * (dx(F(x)) - dx(F(x)).subs(x, y))) == 0
    )
    # Test both second-order primitives on a rectangular monomial basis.
    for r, s in product(range(4), repeat=2):
        z = w - sig * x
        K = x ** (r + 1) * z ** (s + 1) / (u * v * (r + 1) * (s + 1))
        H = x ** (r + 1) * y ** (s + 1) / ((r + 1) * (s + 1))
        for shifted, val in ((op(K), x**r * z**s), (xy(H), x**r * y**s)):
            assert shifted.coeff(a, 0) == shifted.coeff(a, 1) == 0
            assert sp.expand(shifted.coeff(a, 2) - val) == 0
    return dict(shift_identities=4, second_order_primitives=32)


@lru_cache(None)
def ghost(n, j, lower=1):
    if n == 0:
        return [()] if not j else []
    return [
        (k,) + tail
        for k in range(lower, 1 + (j - n * (n - 1) // 2) // n)
        for tail in ghost(n - 1, j - k, k + 1)
    ]


def words(R, J):
    """Neutral ordered raw inputs with a=2."""
    for n1 in range(3):
        for n2 in range(3 - n1):
            k = R - n1 - n2
            if k < 0:
                continue
            kinds = [0] * (2 - n1 - n2) + [1] * n1 + [2] * n2 + [3] * n1 + [4] * n2

            def rec(i, left, w):
                if i == len(kinds):
                    for p in ghost(k, left):
                        yield w + tuple((5, g) for g in p)
                    return
                kind = kinds[i]
                low = w[-1][1] + int(kind >= 3) if i and kinds[i - 1] == kind else 0
                for d in range(low, left - k * (k + 1) // 2 + 1):
                    yield from rec(i + 1, left - d, w + ((kind, d),))

            yield from rec(0, J - 2, ())


def ranks(J, R, charge):
    """Eliminate the classical columns and the two-loop columns in tandem."""
    n = nonzero = relations = 0
    pivots = {}
    for m in words(R, J):
        n += 1
        a = {k: fmpq(v) for k, v in D["classical"](m, charge).items()}
        b = {
            k: fmpq(v.numerator, v.denominator) for k, v in D["two"](m, charge).items()
        }
        assert all(k == 5 and d for w in b for k, d in w)
        nonzero += bool(b)
        while a:
            p = max(a)
            if p not in pivots:
                pivots[p] = a, b
                break
            u, v = pivots[p]
            t = -a[p] / u[p]
            D["plus"](a, u, t)
            D["plus"](b, v, t)
        if not a:
            relations += 1
            assert not b
    assert relations + len(pivots) == n
    return [J, R, list(charge), n, len(pivots), nonzero, relations]


@lru_cache(None)
def generators(d):
    """d-th derivative of c1 c2 c3 by literal Leibniz rule."""
    if d == 0:
        return {(1, 2, 3): 1}
    out = {}
    for w, v in generators(d - 1).items():
        for i in range(3):
            if i < 2 and w[i] + 1 == w[i + 1]:
                continue
            k = w[:i] + (w[i] + 1,) + w[i + 1 :]
            D["add"](out, k, v)
    return out


def ideal(n, J):
    tab = {}
    for d in range(J - 5):
        for q in ghost(n - 3, J - 6 - d):
            v = {}
            for k, a in generators(d).items():
                if set(k).isdisjoint(q):
                    w = tuple(sorted(k + q))
                    v[w] = fmpq((-1) ** sum(i > j for i in k for j in q) * a)
            while v:
                p = min(v, key=lambda g: (sum(x * x for x in g), g))
                if p not in tab:
                    tab[p] = v
                    break
                u = tab[p]
                D["plus"](v, u, -v[p] / u[p])
    return len(tab)


def series(n, upper):
    hilb = [0] * (upper + 1)
    for m in range(n // 2 + 1):
        s = n - 2 * m
        shift = n * (n + 1) // 2 + 2 * m * (m - 1) + 2 * m * s + s * (s - 1)
        if shift > upper:
            continue
        row = [0] * (upper + 1)
        row[shift] = 1
        for k in (m, s):
            for j in range(1, k + 1):
                for d in range(shift + j, upper + 1):
                    row[d] += row[d - j]
        for j, x in enumerate(row):
            hilb[j] += x
    return hilb


def ideal_checks(n, upper):
    start = n * (n + 1) // 2
    hilb = series(n, upper)
    ranks = []
    for j in range(start, upper + 1):
        r = ideal(n, j)
        assert len(ghost(n, j)) - r == hilb[j]
        ranks.append(r)
    return dict(n=n, start=start, ideal_ranks=ranks, quotient=hilb[start:])


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                symbolic=identities(),
                raw=[
                    ranks(J, R, c)
                    for J, R in [(10, 3), (11, 3), (15, 4)]
                    for c in [(1, 2), (1, -1)]
                ],
                exterior=[ideal_checks(n, 37) for n in range(3, 9)],
            ),
            indent=2,
        )
    )

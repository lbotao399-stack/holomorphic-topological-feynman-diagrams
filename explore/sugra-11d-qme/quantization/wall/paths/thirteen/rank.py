"""Fixed-cost test of the determinant-thirteen scalar and the spectator modules."""

import sys
import tempfile
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path[:0] = [
    str(Path(__file__).resolve().parents[1] / name)
    for name in ("twelve", "eleven-scalar")
]
import paths
import projected

import shape

c = shape.c


def module(F, m, count, tau):
    """Unpaired eight-row weight tensored with symmetric type-three marks."""
    for I in c.sh(m):
        alpha = tuple(F[i] + r - i for r, i in enumerate(I))
        J = [j for j in range(8) if j not in I]
        g = tuple(F[i] + r + 5 - i for r, i in enumerate(J))
        mu = tuple(10 - u for u in reversed(alpha))
        if min(mu) < 0:
            continue
        for w in combinations_with_replacement(((2, -1), (3, 0), (4, 1)), count):
            if sum(k for k, i in w) + sum(tau) != sum(mu):
                continue
            colour = c.multiplicity(0, w, mu, tau)
            spin = c.spin(g)
            u = sum(colour[i] * spin[i] for i in colour)
            if u:
                yield (17, 0, w, m, 0, alpha, F, I, g, colour, spin, u)


def dim(V):
    return sum(x[-1] for x in V)


def odd_marks(F, m, count, tau):
    terms = list(module(F, m, count, tau))
    # Only the one-box exchanges between equal entries of F are needed.
    cols = []
    for x in terms:
        alpha, _, I = x[5:8]
        mu = tuple(10 - u for u in reversed(alpha))
        for _, v in c.invariants(x, 13, tau):
            z = {}
            for r, h in enumerate(I):
                if h == 7 or h + 1 in I or F[h] != F[h + 1]:
                    continue
                J = I[:r] + (h + 1,) + I[r + 1 :]
                sign = (-1) ** sum(j - i for i, j in enumerate(I[: r + 1]))
                for j, col in c.extend(v, 4 - r, mu).items():
                    for (w, y), value in col.items():
                        for i in range(3):
                            for u, a in c.merge(w, j, i):
                                for label, b in c.Hmap(y, h - r, i).items():
                                    c.add(z, (J, u, label), sign * value * a * b)
            cols.append(z)
    return dim(terms), len(cols) - sum(1 for _ in c.nullspace(cols))


def large(G, m):
    ell, _a, t = G
    sectors = list(shape.possible_sectors(G, m))
    assert len(sectors) == 1
    v, w, _z, _s, F, _I, _g = sectors[0]
    assert ell == 17 and t.count(2) == 3 + (m == 6)
    if m == 5:
        assert v == ((1, 2, 1), (2, 3, 1)) and not w and F == (9,) * 8
    else:
        assert m == 6 and v == ((1, 1, 1), (2, 3, 1)) and w == ((4, 1, 1),)
        assert F == (12, 11, 10, 9, 9, 9, 9, 9)
    # Resolve the type-two marks only. Before resolving the remaining
    # type-three marks, take the actual differential on those marks.
    for tau in sorted(shape.full((0,) * 5, ((2, 3, 1),))):
        cols, r = odd_marks(F, m, t.count(3), tau)
        print("three trace columns", m, F, tau, cols, r)
        assert r == cols


def create():
    for ell, a, count in [(18, (11, 10, 10, 10), 2), (17, (11, 10, 9, 9), 3)]:
        p = a[:2] + tuple(u - 1 for u in a[2:])
        F = tuple(x for x in p for _ in range(2))
        for m, h in [(6, 4), (5, 2)]:
            tau = (1,) * h + (0,) * (5 - h)
            cols, r = odd_marks(F, m, count, tau)
            print("one new mark", ell, p, m, h, cols, r)
            assert r == cols
    F = (13, 11, 10, 10, 10, 10, 10, 10)
    dims = tuple(dim(list(module(F, m, 2, (0,) * 5))) for m in range(5, 8))
    assert dims == (2, 3, 0)
    print("two old marks", F, dims)
    for h, pairs in [
        (2, [(11, 10, 9, 8), (11, 9, 9, 9)]),
        (3, [(10, 10, 9, 7), (10, 9, 9, 8)]),
    ]:
        for p in pairs:
            G = (17, p, (2,) * h + (3, 3))
            assert not list(shape.possible_sectors(G, 5))
            print("comparison kernels", G, 5, 0)


def run():
    by = defaultdict(lambda: [[], []])
    for j in (0, 1):
        for x in c.allmult(31 - j, 13):
            by[c.group(x)][j].append(x)
    totals = Counter()
    left = {}
    for G, (T, L) in sorted(by.items()):
        if not T:
            continue
        m = T[0][3]
        n = dim(T)
        totals["all"] += n
        if m >= 10:
            totals["first"] += n
            continue
        if not next(shape.possible_sectors(G, m), None):
            totals["shape"] += n
            continue
        if n in (345, 2858):
            large(G, m)
            totals["trace"] += n
            continue
        i = projected.linear_rank(L, 13, (0,) * 5)
        o = projected.linear_rank(T, 13, (0,) * 5)
        j, k = i, o
        if i + o < n:
            j = paths.long_rank(L, 13, (0,) * 5)
            k = paths.long_rank(T, 13, (0,) * 5)
        assert j + k <= n
        if j + k < n:
            left[G] = n - j - k
        print("ranks", m, G, n, i, o, j, k, n - j - k, flush=True)
        totals["ranks"] += j + k
        totals["other"] += n - j - k
        c.place.cache_clear()
        c.highest.cache_clear()
    print("totals", sorted(totals.items()))
    assert left == {
        (17, (11, 10, 9, 8), (2, 2, 3, 3)): 1,
        (17, (11, 9, 9, 9), (2, 2, 3, 3)): 1,
        (17, (11, 10, 9, 9), (3, 3, 3)): 1,
        (18, (11, 10, 10, 10), (3, 3)): 1,
    }, left
    create()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        projected.compile_rows(Path(tmp) / "rows.so")
        run()

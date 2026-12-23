"""Low rank-one wedge maps, exceptional weights and the incoming action."""

from itertools import combinations, combinations_with_replacement
from sympy import Matrix, Rational, diff, expand, symbols


def wedge(b, c):
    if set(b) & set(c):
        return 0, ()
    i = sum(k > h for k in b for h in c)
    return (-1) ** i, tuple(sorted(b + c))


def low(n, coords, exterior):
    rows = {}
    cols = []
    for i in coords:
        for mon in combinations_with_replacement(coords, n + 1):
            col = {}
            for j in set(mon):
                sign, form = wedge((j,), (i,))
                if not sign:
                    continue
                s, f = wedge(exterior, form)
                if not s:
                    continue
                m = list(mon)
                m.remove(j)
                ix = rows.setdefault((tuple(m), f), len(rows))
                col[ix] = sign * s * mon.count(j)
            cols.append(col)
    return Matrix(len(rows), len(cols), lambda i, j: cols[j].get(i, 0)).rank()


def maps():
    cases = [(1, range(5), 40, 14), (2, range(1, 5), 45, 26)]
    for n, coords, dim, rank in cases:
        r = low(n, coords, ())
        w = low(n, coords, (0, 1))
        assert (r, w) == (dim, rank)
        print("order", n, "dimension", r, "wedge rank", w)
    x, z, y1, y2, y3 = symbols("x z y1 y2 y3")
    y = (y1, y2, y3)
    R = x**2 / 2 + sum(t**3 for t in y)
    for degree in [1, 2, 3]:
        mons = [
            m
            for m in combinations_with_replacement((z,) + y, degree)
            if any(t != z for t in m)
        ]
        cols = []
        for m in mons:
            W = 1
            for v in m:
                W *= v
            row = []
            for i, j in combinations(y, 2):
                f = expand(diff(R, i) * diff(W, j) - diff(R, j) * diff(W, i))
                mon = []
                for inputs in combinations_with_replacement((z,) + y, degree + 1):
                    g = f
                    for h in inputs:
                        g = diff(g, h)
                    mon.append(g)
                row.extend(mon)
            cols.append(row)
        rank = Matrix(cols).rank()
        assert rank == len(mons) - (degree == 3)
        print("p degree", degree, "dimension", len(mons), "wedge rank", rank)
    W = z**3 * y1
    g = diff(W, z)
    field = [-3 * x * g / 11] + [-2 * v * g / 11 for v in y]
    assert expand(g + sum(diff(t, v) for t, v in zip(field, (x,) + y))) == 0
    V = R * g + sum(t * diff(R, v) for t, v in zip(field, (x,) + y))
    assert expand(V - Rational(15, 11) * z**2 * R * y1) == 0
    print("incoming coefficient", Rational(15, 11))


def degrees():
    pairs = []
    for t in range(1, 5):
        for J in combinations(range(1, 5), t - 1):
            I = (0,) + J
            budget = 6 - sum(12 * p - 9 for p in I)
            if budget < 0 or budget % 4 or t % 2:
                continue
            units = budget // 4
            required = 6 + 3 * t // 2
            pairs.append((I, units, required))
            print("indices", I, "budget", units, "z count", required)
    assert pairs == [((0, 1), 3, 9), ((0, 2), 0, 9)]
    assert 3 * (3 - 2) + 1 + 2 < 9
    # A positive higher slot costs n-3 units, carrying at most n-1 z powers.
    assert all(
        n - 1 <= 3 * (n - 3) and (n == 4 or n - 1 < 3 * (n - 3)) for n in range(4, 7)
    )
    print("only profile", "eta0 eta1 (z^3 P1)^3")
    for d, I, slots in [(15, [0, 1], [(4, 3)] * 3), (14, [0], [(4, 3)] * 2 + [(6, 2)])]:
        E = 48 + sum(12 * p - 9 for p in I) + sum(4 * (n - 3) for n, k in slots)
        L = (
            69
            + sum(12 * p + Rational(3, 2) for p in I)
            + sum(4 * (n - 3) - 7 * k for n, k in slots)
        )
        assert (E, L) == (44 - 5 * (d - 17), Rational(3, 2) * (20 - (d - 17)))
        print("degree", d, "E", E, "L", L)


if __name__ == "__main__":
    maps()
    degrees()

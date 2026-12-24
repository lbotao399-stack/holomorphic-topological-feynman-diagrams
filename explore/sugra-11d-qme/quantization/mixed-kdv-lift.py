"""Two-ghost Laurent cohomology and the dispersive lift on the three-square family."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb

import sympy as sp
from flint import fmpz_mat


@cache
def partitions(j, first=1):
    if j == 0:
        return ((),)
    return tuple(
        (i + 1, *rest) for i in range(first, j + 1) for rest in partitions(j - i, i)
    )


def basis(d, j):
    return [t for t in partitions(j) if len(t) > d]


def action(d, word, op):
    """Return the Laurent principal part. A tuple entry i is one factor u_i."""
    out = Counter()
    power = d - len(word)
    assert power < 0
    degree = d + int(op in ("B", "B-u"))

    def append(t, c):
        if len(t) > degree:
            out[tuple(sorted(t))] += c

    for i, n in [(1, power), *Counter(word).items()]:
        rest = list(word)
        if i > 1:
            rest.remove(i)
        if op in ("T", "D3"):
            append([*rest, i + (1 if op == "T" else 3)], n)
        else:
            for k in range(1, i + 1):
                pair = [v for v in (k, i + 1 - k) if v > 1]
                append([*rest, *pair], n * comb(i, k))
    if op == "B-u":
        append(word, -1)
    return {k: v for k, v in out.items() if v}


def matrix(d, j, op):
    dom = basis(d, j)
    ran = basis(d + int(op in ("B", "B-u")), j + int(op == "T"))
    where = {m: i for i, m in enumerate(ran)}
    M = fmpz_mat(len(ran), len(dom))
    for k, word in enumerate(dom):
        for t, c in action(d, word, op).items():
            M[where[t], k] = c
    return M


def dimensions(d, j):
    T = matrix(d, j - 1, "T")
    U = matrix(d + 1, j - 1, "T")
    B = matrix(d, j - 1, "B")
    F = matrix(d, j, "B-u")
    assert F * T == U * B
    assert T.rank() == T.ncols() and U.rank() == U.ncols()
    combined = fmpz_mat(F.nrows(), F.ncols() + U.ncols())
    for i in range(combined.nrows()):
        for k in range(combined.ncols()):
            combined[i, k] = F[i, k] if k < F.ncols() else U[i, k - F.ncols()]
    r = combined.rank()
    h1 = combined.ncols() - r - T.ncols()
    h2 = combined.nrows() - r
    assert r == F.rank() + U.ncols() - B.rank()
    return h1, h2


def predicted(d, j):
    def difference(length):
        return sum(len(x) == length for x in partitions(j)) - sum(
            len(x) == length for x in partitions(j - 1)
        )

    if d <= -2:
        n = difference(1 - d - j)
        return n, n
    if d == -1:
        return int(j == 0), int(j == 1)
    return difference(d + 1), 0


def profiles():
    A, B, C, j, d, r = sp.symbols("A B C j d r")
    forms = 2 * j + d + 1 - A - B - C
    weight = 2 * j + (1 + r - A - B - C) / 2
    order = A * (A - 1) / 2 + B * (B - 1) / 2 + C * (C + 1) / 2
    assert not sp.expand(
        2 * (forms - d + r + order - weight)
        - ((A - 1) ** 2 + (B - 1) ** 2 + C * C + r - 1)
    )
    surplus = (2 * (forms + B) - 3 * weight).subs({A: 1, B: 2, C: 0, r: 0})
    assert not sp.expand(surplus - 3 - 2 * (d - j))
    assert sum((-1, -1, -1, 1, 2)) == 0
    print(
        "Multiple KdV ghosts require a single linear vector at a trivalent two-loop root"
    )


def check_classes():
    total = count1 = count2 = 0
    for j in range(12):
        for d in range(-2 * j - 3, j + 1):
            a, b = dimensions(d, j)
            assert (a, b) == predicted(d, j), (d, j, a, b)
            count1 += a
            count2 += b
            total += 1
    print(
        "Exact two-ghost complexes",
        total,
        "total dimensions in degrees 1,2",
        count1,
        count2,
    )


def apply(d, terms, op):
    out = Counter()
    for t, c in terms.items():
        for m, v in action(d, t, op).items():
            out[m] += c * v
    return {m: v for m, v in out.items() if v}


def lift(terms, d, j, n):
    degree, excess = d - n, j + 3 * n
    rhs = {t: -v for t, v in apply(degree + 1, terms, "D3").items()}
    rem = Counter(rhs)
    result = {}
    for t in sorted(partitions(excess), key=len):
        if not rem[t]:
            continue
        slope = degree + excess + len(t) - 1
        assert slope > 0 and len(t) > degree + 1
        result[t] = c = Fraction(rem[t], slope)
        for m, v in action(degree, t, "B-u").items():
            rem[m] -= c * v
        assert not rem[t]
    assert not any(rem.values())
    assert apply(degree, result, "B-u") == rhs
    return result


def check_lift():
    for d, j, t in [(-1, 0, ()), (1, 2, (2, 2)), (-3, 2, (2, 2))]:
        f = {t: 1}
        assert not apply(d, f, "B-u")
        print("Initial degree, excess", d, j)
        for n in range(1, 9):
            f = lift(f, d, j, n)
            assert 3 * (d - n) + (j + 3 * n) == 3 * d + j
            print("power", n, "terms", len(f), "largest pole", max(map(len, f)) - d + n)
            if d == -1 and n == 1:
                assert f == {(4,): 1, (2, 3): -5, (2, 2, 2): 5}
            if d == -1 and n == 2:
                print("second coefficient")
                for m in sorted(f, key=lambda item: (len(item), item)):
                    print(m, "pole", len(m) - d + n, "coefficient", f[m])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    profiles()
    check_classes()
    check_lift()

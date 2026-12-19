"""Finite identities used to count the entire SU(2) derivative-free complex."""

from itertools import combinations, combinations_with_replacement, product
from math import comb

import sympy as sp

from operators import N, graviton, pairs


def remove(m, x):
    if x not in m:
        return 0, m
    i = m.index(x)
    s = (-1) ** (N.LPAR[x] * sum(N.LPAR[y] for y in m[:i]))
    return s * m.count(x), m[:i] + m[i + 1 :]


def contract(p, j, k):
    """Left derivatives d_j d_k with the inverse fundamental trace."""
    out = {}
    for m, v in p.items():
        for c, d in product(range(3), repeat=2):
            if not N.GI[c][d]:
                continue
            r, mm = remove(m, N.lid(abs(k), 0, 0, d))
            s, key = remove(mm, N.lid(abs(j), 0, 0, c))
            if r and s:
                N.padd(
                    out,
                    key,
                    -2 * r * s * v * N.GI[c][d] * (-1) ** ((j < 0) + (k < 0)),
                )
    return out


def laplace(p, i):
    return N.plin(
        [
            (1, contract(p, 1 << i, 7)),
            (-1, contract(p, pairs[(i + 1) % 3], pairs[(i + 2) % 3])),
        ]
    )


def commutators():
    letters = [N.lid(j, 0, 0, c) for j, c in product(range(1, 8), range(3))]
    monomials = [(x,) for x in letters]
    monomials += [m for m in combinations_with_replacement(letters, 2) if N.ksort(m)[0]]
    assert len(monomials) == 21 + 222
    for i in range(3):
        nonzero = 0
        for m in monomials:
            p = {m: 1}
            assert laplace(N.Q0(p), i) == N.Q0(laplace(p, i)) == {}
            nonzero += bool(contract(N.Q0(p), 1 << i, 7))
        assert nonzero
        for j in range(3):
            w = graviton(j)
            assert not laplace(w, i)
            for x in letters:
                u = N.LJ[x]
                s = 1 << i
                t = 1 << j
                target = {}
                if u & s and not (u ^ s) & t:
                    sign = N.tsgn(s, u ^ s) * N.tsgn(t, u ^ s)
                    target = {(N.lid((u ^ s) | t, 0, 0, N.LC[x]),): sign}
                assert laplace(N.pmul({(x,): 1}, w), i) == target
        print(
            "slot",
            i + 1,
            "linear + quadratic",
            len(monomials),
            "cancellations",
            nonzero,
            "trace brackets",
            3 * (1 + len(letters)),
        )


def overlap():
    # In trace orthonormal coordinates. Suppress the common 1/(2 lambda).
    v = sp.Matrix(sp.symbols("v1:4"))
    f = sp.Matrix(sp.symbols("f1:4"))
    p = sp.Matrix(sp.symbols("p1:4"))
    xi = [sp.eye(3)[:, i] / v[i] for i in range(3)]
    homotopy = []
    for i in range(3):
        u, t = xi[i], xi[(i + 1) % 3]
        assert sp.cancel(u.cross(t).dot(v.cross(p)) - (t - u).dot(p)) == 0
        homotopy.append(-u.cross(t).dot(f))
    assert sp.cancel(sum(homotopy) * sp.prod(v) + v.dot(f)) == 0

    # Exterior algebra on a,b,z, in this order. Use coefficient dictionaries.
    w, x, y, s = sp.symbols("w X Y s")

    def mul(left, right):
        d = {}
        for i, j in product(left, right):
            if i & j:
                continue
            d[i | j] = sp.cancel(d.get(i | j, 0) + left[i] * right[j] * N.tsgn(i, j))
        return {i: c for i, c in d.items() if c}

    a, b, z = {1: 1}, {2: 1}, {4: 1}
    xx, yy = {0: x, 6: 1 / w}, {0: y, 5: -1 / w}
    u = {4: s}
    for coeff, term in ((-2, mul(xx, a)), (-1, mul(yy, b))):
        for i, c in term.items():
            u[i] = sp.cancel(u.get(i, 0) + coeff * c)
    assert u == {1: -2 * x, 2: -y, 4: s, 7: -3 / w}
    assert mul({0: s, 3: -3 / w}, z) == {4: s, 7: -3 / w}
    print("overlaps", len(homotopy), "residue -w, abz coefficient", u[7])


def graviton_ranks():
    # Each traceless generator is a coefficient row on the three odd variables.
    x = sp.symbols("x1:4")
    rows = [
        tuple(x[i] if k == j else 0 for k in range(3))
        for i, j in product(range(3), repeat=2)
        if i != j
    ]
    rows += [(x[0], -x[1], 0), (x[0], 0, -x[2])]
    for k, r, expected in ((1, 0, 8), (1, 1, 18), (2, 0, 18), (3, 0, 10)):
        powers = list(combinations_with_replacement(x, k + r))
        matrix = []
        for choice in combinations(rows, k):
            minors = [
                sp.Matrix(choice).extract(range(k), slots).det()
                for slots in combinations(range(3), k)
            ]
            for f in x if r else [1]:
                polynomials = [sp.Poly(f * u, *x) for u in minors]
                matrix.append(
                    [p.coeff_monomial(sp.prod(m)) for p in polynomials for m in powers]
                )
        m = sp.Matrix(matrix)
        assert m.rank() == expected
        print("odd factors, extra scalars", k, r, "shape", m.shape, "rank", expected)


def index():
    x, z, u, v = sp.symbols("x z u v")

    # Rational summation over nonnegative powers of w and scalar pairs.
    def count(f, k):
        return u * f.diff(u) + 2 * v * f.diff(v) + k * f

    series = 1 / ((1 - u) * (1 - v))
    even = x**3
    for k in range(4):
        h = count(count(series, k + 1), k + 2) / 2
        even += (-1) ** k * comb(3, k) * x ** (3 * k) * h.subs({u: x**4, v: x**2})
    even = sp.cancel(even)

    # Weyl constant term. The denominator contains (z-x)^3 (z-x^3).
    def weight(t):
        return (1 - x**2 * t) ** 3 / ((1 - x * t) ** 3 * (1 - x**3 * t))

    regular = (1 - z) * weight(1) * weight(z) * (z - x**2) ** 3
    simple = regular.subs(z, x**3) / (x**3 - x) ** 3
    triple = sp.diff(regular / (z - x**3), z, 2).subs(z, x) / 2
    full = sp.cancel(simple + triple)
    odd = -(x**12) * (1 - x) ** 3 / ((1 - x**4) ** 3 * (1 - x**6))
    assert sp.cancel(full - even - odd) == 0
    print("even numerator", sp.cancel(even * (1 - x**2) ** 3 * (1 - x**4) ** 3))
    print(
        "full numerator", sp.cancel(full * (1 - x**6) * (1 - x**4) ** 3 / (1 - x) ** 3)
    )
    print("odd numerator", sp.cancel((full - even) * (1 - x**6) * (1 - x**4) ** 3))
    for n in range(6):
        levels = [8 * comb(n - m + 2, 2) for m in range(n + 1)]
        assert sum(levels) == 8 * comb(n + 3, 3)
        print("length", 7 + 2 * n, "unsigned", sum(levels), "by excitation", levels)


if __name__ == "__main__":
    commutators()
    overlap()
    graviton_ranks()
    index()

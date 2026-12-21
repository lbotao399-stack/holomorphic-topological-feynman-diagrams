"""E-string sources from signed USp weights. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product


def basis(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def plus(u, v):
    return tuple(a + b for a, b in zip(u, v))


# Doubled D8 roots and positive-chirality spinor weights inside E8.
roots = []
for i, j in combinations(range(8), 2):
    for s, t in product((-2, 2), repeat=2):
        w = [0] * 8
        w[i], w[j] = s, t
        roots.append(w)
spin = [w for w in product((-1, 1), repeat=8) if sum(w) % 4 == 0]
assert (len(roots), len(spin)) == (112, 128)
for i, j in product(range(8), repeat=2):
    for rep, index in ((roots, 14), (spin, 16)):
        assert sum(w[i] * w[j] for w in rep) == 4 * 2 * index * (i == j)
print("Tr_248/30 restricted to SO(16) = (14 + 16)/30 tr_16")

# Polarize the Dirac coefficients in 1302.2918 Table 2.2.
# Remove q sign(m) / pi^2 and the squared background charge or dimension.
assert -3 * F(1, 48) == -F(1, 4) / 4
assert -F(1, 384) == -F(1, 48) / 8


def sources(phi, mf=(0,) * 8, ma=0):
    """96 times the source in each Cartan direction. Columns are
    p1(T), c2(L), c2(R), then the eight SO(16) two-plane traces.
    At a zero mass leave the state in the low-energy theory.
    """
    rank = len(phi)
    out = [[0] * 11 for _ in phi]
    fund = [tuple(s * x for x in e) for e in basis(rank) for s in (-1, 1)]
    antisym = [plus(u, v) for u, v in combinations(fund, 2)]
    adj = [plus(u, v) for u, v in combinations_with_replacement(fund, 2)]
    assert sum(not any(w) for w in antisym) == rank
    assert sum(not any(w) for w in adj) == rank

    # Pure dynamical cubic terms vanish at the undeformed point. The
    # short roots cancel against the antisymmetric, leaving only axes.
    if not ma and not any(mf):
        cubic = [0] * rank
        assert Counter(adj) == Counter(antisym) + Counter(plus(w, w) for w in fund)
        for w in fund:
            twice = plus(w, w)
            sign = (dot(w, phi) > 0) - (dot(w, phi) < 0)
            for i, charge in enumerate(w):
                cubic[i] += sign * (8 * charge**3 - twice[i] ** 3)
        assert not any(cubic)

    def doublet(weights, mass, column, sign):
        # One signed gauge weight per symplectic half. Two opposite
        # background weights have the same square but can have different masses.
        for w in weights:
            m = sign * sum(a * b for a, b in zip(w, phi))
            signed = sum((m + t > 0) - (m + t < 0) for t in (-mass, mass))
            for i, q in enumerate(w):
                if q:
                    out[i][0] += q * signed
                    out[i][column] += (12 if column < 3 else 6) * q * signed

    for j, mass in enumerate(mf):
        doublet(fund, mass, 3 + j, 1)
    doublet(antisym, ma, 1, 1)
    doublet(adj, 0, 2, -1)
    return list(map(tuple, out))


def normal(row):
    assert len(set(row[3:])) == 1
    return tuple(F(c, 96) for c in row[:4])


def expected(i):
    return (F(1, 4), i - 1, -i, F(1, 4))


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


# External coefficients are p1(T), c2(L), c2(R), Tr F^2 and p2(T).
# The 11 tests separate every quadratic monomial and the independent p2.
unit = basis(5)
tests = unit + [plus(u, v) for u, v in combinations(unit[:4], 2)]


def forms(test):
    p, l, r, f, z = test
    chi, pn = l - r, -2 * (l + r)
    i4 = F(f + p + pn, 4)
    i8 = F(chi**2 + z, 48) - F((pn - p) ** 2, 192)
    hyper = F(7 * p**2 - 4 * z, 5760) + F(l * p, 48) + F(l**2, 24)
    tensor = F(23 * p**2 - 116 * z, 5760) + F(r * p, 48) + F(r**2, 24)
    assert hyper + tensor == F(chi**2, 24) - i8

    def m5(n):
        return F(n**3 * chi**2, 24) - n * i8

    def es(n):
        return F(n**3 * chi**2, 6) + F(n**2 * chi, 2) * i4 + n * (i4**2 / 2 - i8)

    return chi, i4, hyper, tensor, m5, es


for rank in range(1, 17):
    rows = list(map(normal, sources(range(1, rank + 1))))
    assert rows == [expected(i + 1) for i in range(rank)]
    for test in tests:
        chi, i4, hyper, tensor, m5, es = forms(test)
        values = [dot(row, test) for row in rows]
        assert all(v == i4 + F(2 * i + 1, 2) * chi for i, v in enumerate(values))
        assert es(rank) == rank * (tensor + hyper) + sum(v**2 for v in values) / 2
        assert es(1) - hyper == tensor + (i4 + F(chi, 2)) ** 2 / 2
print("ranks 1..16, full signed weights, 11 independent degree-eight coefficients pass")
print(
    "rank 4 sources (p1, c2L, c2R, Tr F^2)",
    [tuple(map(str, normal(r))) for r in sources([1, 2, 3, 4])],
)

# Independent partially coincident spectra. The zero-mass sector is retained.
splits = 0
for rank in range(1, 17):
    for m in range(rank):
        s = rank - m
        rows = list(map(normal, sources([0] * m + [3] * s)))
        assert all(not any(row) for row in rows[:m])
        assert all(row == expected(m + F(s + 1, 2)) for row in rows[m:])
        for test in tests:
            chi, i4, hyper, tensor, m5, es = forms(test)
            cs = sum(dot(row, test) for row in rows[m:])
            assert cs == s * (i4 + F(2 * m + s, 2) * chi)
            assert es(rank) - es(m) - m5(s) == cs**2 / (2 * s)
            if m:
                assert es(rank) - hyper == es(m) - hyper + m5(s) + cs**2 / (2 * s)
        splits += 1
print("partial splits including diagonal", splits, "proper splits", splits - 16)

# Two freely moving stacks, a signed permutation and mass thresholds.
rows = list(map(normal, sources([0, 0, 3, 3, 3, 7, 7])))
assert rows[2:5] == [expected(4)] * 3
assert rows[5:] == [expected(F(13, 2))] * 2
for test in tests:
    chi, i4, hyper, tensor, m5, es = forms(test)
    assert es(7) == es(2) + m5(3) + m5(2) + sum(dot(row, test) ** 2 for row in rows) / 2
signed = list(map(normal, sources([-7, 2, -4])))
assert signed == [
    tuple(-v for v in expected(3)),
    expected(1),
    tuple(-v for v in expected(2)),
]
phi = [3, 7]
base = sources(phi)
assert sources(phi, (2,) * 8, 3) == base
cross_f = sources(phi, (4,) + (0,) * 7)
assert plus(cross_f[0], [4, 0, 0, 24] + [0] * 7) == base[0]
assert cross_f[1] == base[1]
cross_a = sources(phi, ma=5)
jump = [4, 48, 0] + [0] * 8
assert plus(base[0], jump) == cross_a[0] and plus(cross_a[1], jump) == base[1]
print("two moving blocks, signed Weyl permutation and both mass thresholds pass")

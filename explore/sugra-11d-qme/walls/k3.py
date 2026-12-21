"""Exact K3 pushforwards of the two heat wheels and six-dimensional indices."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Enable assertions")


class Poly(dict):
    """Commuting variables with sorted string monomials and rational coefficients."""

    def __add__(self, other):
        out = self.copy()
        for term, c in polynomial(other).items():
            out[term] = out.get(term, 0) + c
            if not out[term]:
                del out[term]
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({term: -c for term, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = Counter()
        for a, ca in self.items():
            for b, cb in polynomial(other).items():
                out["".join(sorted(a + b))] += ca * cb
        return Poly({term: c for term, c in out.items() if c})

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self * Fraction(1, n)

    def __pow__(self, n):
        out = polynomial(1)
        for _ in range(n):
            out *= self
        return out

    def at(self, **values):
        out = Poly()
        for term, c in self.items():
            item = polynomial(c)
            for v in term:
                item *= values.get(v, Poly({v: 1}))
            out += item
        return out

    def integral(self):
        return Poly(
            {m.replace("h", ""): c for m, c in self.items() if m.count("h") == 1}
        )


def polynomial(value):
    if isinstance(value, Poly):
        return value
    return Poly({"": value}) if value else Poly()


def variables(names):
    return [Poly({name: 1}) for name in names]


# E8 roots in doubled coordinates, with the SU(2) in direction e7-e8.
roots = [r for r in product((-1, 1), repeat=8) if sum(r) % 4 == 0]
for i, j in combinations(range(8), 2):
    for s, t in product((-2, 2), repeat=2):
        r = [0] * 8
        r[i], r[j] = s, t
        roots.append(tuple(r))
assert len(set(roots)) == len(roots) == 240
charges = [(r[6] - r[7]) // 2 for r in roots]
assert Counter(charges) == {0: 126, 1: 56, -1: 56, 2: 1, -2: 1}
assert sum(q**2 for q in charges) == 60 * (1 + 1)
cartan = variables("ABCDEFGH")
moments = {2: Counter(), 4: Counter(), 6: Counter()}
for r in roots:
    weight = sum(a * b for a, b in zip(r, cartan))
    power = polynomial(1)
    for d in range(1, 7):
        power *= weight
        if d in moments:
            moments[d].update(power)
t2, t4, t6 = [Poly({m: c for m, c in f.items() if c}) for f in moments.values()]
assert 100 * t4 == t2**2 and 7200 * t6 == t2**3


def e7moment(charge, degree):
    h = cartan[:7] + [cartan[6]]
    return sum(
        sum(a * b for a, b in zip(r, h)) ** degree
        for r, q in zip(roots, charges)
        if q == charge
    )


f2, f4 = [e7moment(1, d) for d in (2, 4)]
assert e7moment(-1, 2) == f2 and e7moment(-1, 4) == f4
assert e7moment(0, 2) == 3 * f2 and t2.at(H=cartan[6]) == 5 * f2
assert 24 * f4 == f2**2 and 6 * e7moment(0, 4) == f2**2
print("E8 roots", len(roots), "SU(2) charges", sorted(Counter(charges).items()))
print("E8 trace ratios 1/100 1/7200, E7 quadratic 3 and quartic 1/24 1/6")

# h is K3 top degree with integral 1. Only the coefficient of h survives.
p, z, x, y, k, l, h, v, q = variables("pzxyklhvq")
a = 2 * (x + k * h)
t = -(p - 48 * h)
u = p**2 - 2 * z
A2, A4, A6 = 60 * a, 36 * a**2, 30 * a**3
gauge = (
    A6 / 2
    - 5 * A4 * t / 8
    + A2 * (u / 16 + 5 * t**2 / 32)
    - 248 * (v / 504 + t * u / 192 + 5 * t**3 / 1152)
) / 720
closed = (62 * v / 63 - 7 * t * u / 6 + 5 * t**3 / 18) / 1440
I4 = x + p / 4
X8 = (p**2 - 4 * z) / 192
total4 = I4 + (k - 12) * h
total8 = ((p - 48 * h) ** 2 - 4 * (z - 48 * p * h)) / 192
assert total8.integral() == p / 2
wall = gauge.integral() + closed.integral()
assert wall == (total4**3 / 6 + total4 * total8).integral()
assert wall == (k - 12) * (X8 + I4**2 / 2) + p * I4 / 2
assert wall != (k - 12) * (X8 + I4**2 / 2)

# Ordinary six-dimensional indices at zero normal and R symmetry fields.
A = (7 * p**2 - 4 * z) / 5760
L = (7 * z - p**2) / 45
tensor = A - L / 8
gravity = -(5 * A - p**2 / 24 + (p**2 - 2 * z) / 12) + L / 8
assert tensor + A == X8
assert 5760 * gravity == -291 * p**2 + 1092 * z
universal = gravity + tensor + 20 * A
assert 2 * closed.integral() == universal
# K3 Dirac indices of the trivial line and complexified real tangent bundle.
trivial = Fraction(48, 24)
tangent = 4 * trivial - 48
assert (trivial, tangent) == (2, -40)
AT = 6 * A - p**2 / 24 + (p**2 - 2 * z) / 12
assert closed.integral() == -(trivial * (AT - 2 * A) + tangent * A) / 4
print("5760 times the half closed wheel integral = -64 p1^2 + 448 p2")


def hyper(dim, tr2, tr4):
    return dim * A + tr2 * p / 48 + tr4 / 24


fund = hyper(56, 24 * x, (24 * x) ** 2 / 24)
adj7 = hyper(133, 3 * 24 * x, (24 * x) ** 2 / 6)
adj8 = hyper(248, 120 * x, (120 * x) ** 2 / 100)
modes = (k - 4) * fund / 2 + (2 * k - 3) * A - adj7
# Internal indices for the SU(2) triplet, singlet and doublet.
assert (
    gauge.integral()
    == -((3 * trivial - 4 * k) * A + trivial * adj7 + (2 * trivial - k) * fund) / 2
)
assert gauge.integral() == modes
assert gauge.integral().at(k=0) == -adj8
assert modes == (30 * k - 248) * A + (k - 12) * x**2 / 2 + (k - 10) * p * x / 4
print(
    "open wheel integral = bundle + charged hypers - adjoint index, including E8 at k=0"
)


def sw(n, field):
    # Seiberg-Witten (4.2), divided by 16.
    r, b = -2 * p, 4 * field
    return (r / 2 - b) * ((n - 8) * r / 4 - (n - 12) * b / 2) / 16


N = 24 - k - l
loop = wall + wall.at(k=l, x=y) + N * (tensor + A)
assert loop == universal + modes + modes.at(k=l, x=y) + N * X8
assert loop == sw(k, x) + sw(l, y)
assert (
    loop
    == ((k - 12) * x**2 + (l - 12) * y**2) / 2
    + ((k - 10) * x + (l - 10) * y) * p / 4
    + (8 - N) * p**2 / 32
)
assert not any("z" in m or ("x" in m and "y" in m) for m in loop)
assert (
    loop.at(l=24 - k)
    == (-2 * p - 4 * x - 4 * y) * (-2 * p - 2 * (k - 12) * (x - y)) / 16
)
assert loop.at(k=k - q) - loop == -q * I4**2 / 2
assert wall - wall.at(k=k - q) == q * (X8 + I4**2 / 2)
# Independent trace form, Ohmori-Shimizu-Tachikawa (3.2).
r2, r4, b = -2 * p, 2 * (p**2 - 2 * z), 4 * x
assert (
    q * (X8 + I4**2 / 2) == q * (r4 / 12 + 5 * r2**2 / 48 - r2 * b / 2 + b**2 / 2) / 16
)
print(
    "symbolic two-wall loop = Seiberg-Witten (4.2)/16, smooth factorization and Q transition pass"
)

charges = [0, *range(4, 25)]
counts = Counter()
for i, j in product(charges, repeat=2):
    n = 24 - i - j
    if n < 0:
        continue
    H, V, T = 20 + n, 0, 1 + n
    spectrum = universal + n * (tensor + A)
    for m, field in ((i, x), (j, y)):
        if m:
            H += 28 * (m - 4) + 2 * m - 3
            V += 133
            spectrum += modes.at(k=m, x=field)
        else:
            V += 248
            spectrum -= adj8.at(x=field)
    assert H - V + 29 * T == 273
    assert spectrum == loop.at(k=i, l=j)
    counts[(i > 0) + (j > 0)] += 1
    if (i, j) in ((0, 0), (24, 0), (12, 12), (4, 4), (11, 12)):
        print("k1 k2 N", i, j, n, "H V T", H, V, T)
print(
    "ordered sectors",
    sum(counts.values()),
    "by number of E7 factors",
    sorted(counts.items()),
)

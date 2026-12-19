"""Exact full nonlinear jet identities. Free derivatives of the potential,
density and odd vector, with inverse density and the coupling kept symbolic.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial
import sympy as sp

DIM = range(5)
RHO = ("r", 0, ())
INV = ("s", 0, ())


def parity(letter):
    return letter[0] in ("X", "k")


class Poly(dict):
    def __add__(self, other):
        out = self.copy()
        for key, x in other.items():
            out[key] = out.get(key, 0) + x
            if not out[key]:
                del out[key]
        return Poly(out)

    def __neg__(self):
        return Poly({key: -v for key, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({k: x * other for k, x in self.items() if x * other})
        out = Counter()
        for a, x in self.items():
            for b, y in other.items():
                key, sign = mul(a, b)
                if sign:
                    out[key] += sign * x * y
        return Poly({key: v for key, v in out.items() if v})

    __rmul__ = __mul__


ZERO = Poly()
ONE = Poly({(): 1})


@lru_cache(120000)
def mul(a, b):
    sign = 1
    for x in a:
        if not parity(x):
            continue
        for y in b:
            if parity(y):
                if x == y:
                    return (), 0
                if x > y:
                    sign = -sign
    v = list(a + b)
    while RHO in v and INV in v:
        v.remove(RHO)
        v.remove(INV)
    return tuple(sorted(v)), sign


def gen(letter):
    return Poly({(letter,): 1})


def X(i, *indices):
    return gen(("X", i, tuple(sorted(indices))))


def c(i, *indices):
    return gen(("c", i, tuple(sorted(indices))))


def form(i, j):
    return c(j, i) - c(i, j)


def der(a, letter):  # 'D', 'Q', 'i', or exterior contraction 'k'
    odd = a[0] != "D"
    x = Poly()
    for key, t in letter.items():
        for j, b in enumerate(key):
            term = rule(a, b)
            if term:
                left = Poly({key[:j]: t})
                right = Poly({key[j + 1 :]: 1})
                x += left * term * right
            if odd and parity(b):
                t = -t
    return x


def D(i, p):
    return der(("D", i), p)


def Q(p):
    return der(("Q", 0), p)


def ins(i, p):
    return der(("i", i), p)


def wedge(i):
    a, b, c, d = sorted(set(DIM) - {i})
    return (-1) ** i * (
        form(a, b) * form(c, d) - form(a, c) * form(b, d) + form(a, d) * form(b, c)
    )


def total(ps):
    return sum(ps, ZERO)


@lru_cache(None)
def rule(a, b):
    op, i = a
    tag, j, idx = b
    if op in ("i", "k"):
        return ONE if b == ("X" if op == "i" else "k", i, ()) else ZERO
    if tag in ("g", "k"):
        return ZERO
    if b == INV:
        return -gen(INV) * gen(INV) * rule(a, RHO)
    if op == "D":
        return gen((tag, j, tuple(sorted(idx + (i,)))))
    if idx:
        return D(idx[0], rule(a, (tag, j, idx[1:])))
    if tag == "X":
        return -total(X(h) * X(j, h) for h in DIM) + gen(("g", 0, ())) * gen(
            INV
        ) * wedge(j)
    if tag == "c":
        # On F=d gamma, exact d beta' may be suppressed.
        return -total(X(h) * c(j, h) + X(h, j) * c(h) for h in DIM)
    assert tag == "r"
    return -total(D(h, gen(RHO) * X(h)) for h in DIM)


def koszul(p):
    return total(D(i, der(("k", i), p)) for i in DIM)


def insertion(p):
    return total(ins(i, der(("k", i), p)) for i in DIM)


def exp_insert(p, sign):
    y = p
    for j in range(1, 6):
        p = sign * insertion(p)
        fact = factorial(j)
        assert all(v % fact == 0 for v in p.values())
        y += Poly({k: v // fact for k, v in p.items()})
    return y


def check_identities():
    assert not total(D(i, wedge(i)) for i in DIM)
    assert all(not total(wedge(i) * form(i, j) for i in DIM) for j in DIM)
    generators = (
        [gen(RHO), gen(INV)]
        + [X(i) for i in DIM]
        + [form(i, j) for i, j in combinations(DIM, 2)]
    )
    cartan = 0
    for p in generators:
        assert Q(Q(p)) == ZERO
        for i in DIM:
            assert ins(i, Q(p)) + Q(ins(i, p)) == -D(i, p)
            cartan += 1
    print(
        "full Q^2",
        len(generators),
        "Cartan",
        cartan,
        "divergence and kernel of the Pfaffian vector",
    )
    a = X(0) * X(1) * X(2) * form(0, 3) * gen(INV)
    checks = 0
    for size in range(4):
        for subset in combinations(range(3), size):
            p = a
            for i in subset:
                p *= gen(("k", i, ()))
            assert Q(insertion(p)) - insertion(Q(p)) == -koszul(p)
            assert insertion(koszul(p)) == koszul(insertion(p))
            assert exp_insert(exp_insert(p, 1), -1) == p
            checks += 1
    # Include all five simultaneous insertions without expanding the
    # exponential on a large polynomial twice.
    p = ONE
    for i in DIM:
        p *= X(i) * gen(("k", i, ()))
    q = exp_insert(p, 1)
    assert len(q) == 32 and exp_insert(q, -1) == p
    assert exp_insert(Q(p), 1) == Q(q) + koszul(q)
    print("translation conjugations", checks + 1, "full exterior expansion", len(q))


def check_chart():
    t = sp.Symbol("t", nonzero=True)
    a, b, c, d, e, f = sp.symbols("a b c d e f")
    h, j, k = sp.symbols("h j k")
    # Covectors as columns. t*(e^1+u) wedge (e^2+v) plus the remainder.
    u = sp.Matrix([1, 0, a, b, c])
    v = sp.Matrix([0, 1, d, e, f])
    z = t * (u * v.T - v * u.T)
    assert all(
        sp.expand(z[0, i] * z[1, ell] - z[0, ell] * z[1, i] - t * z[i, ell]) == 0
        for i, ell in combinations((2, 3, 4), 2)
    )
    zz = z.copy()
    for (i, ell), coef in zip(((3, 4), (2, 4), (2, 3)), (h, -j, k), strict=True):
        zz[i, ell] += coef
        zz[ell, i] -= coef

    def pf(i):
        r, s, ell, m = sorted(set(DIM) - {i})
        return sp.expand(
            (-1) ** i
            * (zz[r, s] * zz[ell, m] - zz[r, ell] * zz[s, m] + zz[r, m] * zz[s, ell])
        )

    w = sp.Matrix([pf(i) for i in DIM])
    assert w[2:] == [t * h, t * j, t * k]
    assert (zz * w).applyfunc(sp.expand) == sp.zeros(5, 1)
    # (G^{-1})^T transports the standard covectors to t*u and v.
    gi = sp.Matrix.vstack(t * u.T, v.T, sp.diag(1, 1, 1 / t, 1, 1)[2:, :])
    assert gi.det() == 1
    dz = sp.zeros(5)
    dz[0, 1], dz[1, 0] = 1, -1
    assert (gi.T * dz * gi - z).applyfunc(sp.expand) == sp.zeros(5)
    g = gi.inv()
    coeff = [g.diff(x) * gi for x in (t, a, b, c, d, e, f)]
    for x, m in zip((t, a, b, c, d, e, f), coeff, strict=True):
        assert m.trace() == 0 and (z.diff(x) + m.T * z + z * m).applyfunc(
            sp.expand
        ) == sp.zeros(5)
    for (x, m), (y, n) in combinations(
        zip((t, a, b, c, d, e, f), coeff, strict=True), 2
    ):
        assert (n.diff(x) - m.diff(y) - m * n + n * m).applyfunc(sp.expand) == sp.zeros(
            5
        )
    print(
        "rank-two chart, oriented regular sequence, SL5 frame, 7 transport and 21 Maurer-Cartan identities"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check_chart()
    check_identities()

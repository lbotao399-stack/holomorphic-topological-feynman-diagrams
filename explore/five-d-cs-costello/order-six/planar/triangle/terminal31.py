"""Exact periods for three marks of an octahedron with a terminal star."""

import json
from collections import defaultdict
from math import lcm
from flint import fmpq_poly as Pol
from flint import fmpq as Q, fmpq_mat as M, fmpz_mpoly_ctx as Poly
from functools import cache
from math import prod, comb, factorial as fac
import tri, link_star

T = tri.tri(4)[13]


def lin(t, X, Y):
    return tuple(t * x + (1 - t) * y for x, y in zip(X, Y))


def positions(h, s, l, u, v, z, w, x, t, p, q, r):
    C = x * (1 - u) + (1 - x) * (1 - v)
    U, V = (u, 0), (0, v)
    S = (w, 1 - w)
    Y = lin(l, lin(x, U, V), (z, 1 - z))
    Yr = lin(s, Y, S)
    Y0 = lin(h, Yr, Y)
    Y1 = lin(p, Y0, lin((1 - x) * r * t, V, U))
    Y2 = lin(q, Y0, lin(x * t, U, V))
    return C, [(1, 0), (0, 1), (0, 0), Yr, Y0, Y1, Y2]


def ratio(p, q):
    return p * (1 - q) / (q * (1 - p))


def tau(x, t, r):
    return 1 - (x + (1 - x) * r) * t


def term(h, s, l, u, v, z, w, x, t, p, q):
    r = ratio(p, q)
    C, Y = positions(h, s, l, u, v, z, w, x, t, p, q, r)
    A, B = Y[4]
    vector = (
        l
        * (1 - l)
        * C**2
        * (l * r * t * u * v * x * (1 - x) * (1 - h - h * s) + p / (1 - p) * A * B)
    )
    F = (1 - s) * (1 - h) * vector / 2
    square = (
        s
        * (1 - h)
        / h
        * (1 - p) ** 3
        * (1 - q) ** 3
        / p
        / q
        * tau(x, t, r)
        / x
        / (1 - x)
    )
    return F, square, Y


class Jet:
    """Exact first derivatives for the original length Jacobian."""

    def __init__(self, x, d=None):
        if isinstance(x, Jet):
            self.x = x.x
            self.d = x.d
        else:
            self.x = Q(x)
            self.d = d or [Q(0)] * 11

    def __add__(self, y):
        y = Jet(y)
        return Jet(self.x + y.x, [u + v for u, v in zip(self.d, y.d)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, [-v for v in self.d])

    def __sub__(self, y):
        return self + -Jet(y)

    def __rsub__(self, y):
        return Jet(y) + -self

    def __mul__(self, y):
        y = Jet(y)
        return Jet(self.x * y.x, [u * y.x + v * self.x for u, v in zip(self.d, y.d)])

    __rmul__ = __mul__

    def inv(self):
        return Jet(1 / self.x, [-u / self.x**2 for u in self.d])

    def __truediv__(self, y):
        return self * Jet(y).inv()

    def __rtruediv__(self, y):
        return Jet(y) * self.inv()


def weights(h, s, l, u, v, z, w, x, t, p, q):
    a = (1 - h) * p / (1 - h * p)
    b = (1 - h) * q / (1 - h * q)
    y = h / (1 - h)
    r = ratio(p, q)
    U = l * x / a
    V = l * (1 - x) / b
    W = l * x * (1 - x) * t / (b * (1 - a) * tau(x, t, r))
    Aq = (l * x - W * (b - a)) / (1 - a)
    Bq = (l * (1 - x) + W * (b - a)) / (1 - b)
    psi = [1, 1, 1, 1, 1 / (1 - h), 1 / (1 - p * h), 1 / (1 - q * h)]
    E = {
        (0, 3): y * (1 - s) * w / s,
        (1, 3): y * (1 - s) * (1 - w) / s,
        (3, 4): y,
        (0, 4): (1 - l) * z,
        (1, 4): (1 - l) * (1 - z),
        (0, 5): U * u,
        (2, 5): U * (1 - u),
        (1, 6): V * v,
        (2, 6): V * (1 - v),
        (4, 5): Aq,
        (4, 6): Bq,
        (5, 6): W,
    }
    return [psi[i] * psi[j] * E[i, j] for i, j in tri.diags(T)]


def check(args):
    J = weights(*[Jet(x, [int(i == j) for j in range(11)]) for i, x in enumerate(args)])
    det = M([[1] + [x / z.x for x in z.d] for z in J]).det()
    t = [z.x for z in J]
    C = link_star.incidence(tuple(tri.diags(T)), 4)
    L = C.transpose() * link_star.weighted(C, t)
    L1 = M([row[3:] for row in L.tolist()[3:]])
    test = L1.inv() * M([[-row[0], -row[1]] for row in L.tolist()[3:]])
    F, sq, Y = term(*args)
    assert test == M([list(v) for v in Y[3:]])
    U = L1.det()
    f = link_star.full(T, 3, t) * prod(t[:-1]) * abs(det)
    assert all(z > 0 for z in t) and det
    assert (F > 0) == (f > 0) and F**2 * sq == f**2 / U**5

    return [str(F), str(sq)]


def components():
    """Area polynomial and two coefficients against the common measure."""
    h, s, l, u, v, z, w, x, t, p, q, r = Poly.get(tuple("hsluvzwxtpqr")).gens()
    C, Y = positions(h, s, l, u, v, z, w, x, t, p, q, r)

    def area(i, j, k):
        a, b = Y[i]
        c, d = Y[j]
        e, f = Y[k]
        return (c - a) * (f - b) - (d - b) * (e - a)

    W = sum(area(*F) ** 2 for F in T)
    A, B = Y[4]
    joined = [
        l**2 * (1 - l) * C**2 * r * t * u * v * x * (1 - x) * (1 - h - h * s),
        l * (1 - l) * C**2 * A * B,
    ]
    return W, joined


def gram(F):
    """Integrate h,s,l,u,v,z,w after removing one factor of pi."""
    dims = list(map(int, F.degrees()))[:7]
    a = [
        [
            Q(3 * prod(2 * i + 1 for i in range(j)), 2 ** (j + 2) * fac(j + 2))
            for j in range(dims[0] + 1)
        ],
        [Q(4, (2 * j + 3) * (2 * j + 5)) for j in range(dims[1] + 1)],
    ]
    a.extend([[Q(1, j + 1) for j in range(d + 1)] for d in dims[2:]])
    den = [lcm(*(int(v.q) for v in row)) for row in a]
    B = [[int(v * d) for v in row] for row, d in zip(a, den)]
    out = defaultdict(int)
    for i in range(len(F)):
        mon, c = F.monomial(i), F.coefficient(i)
        row = tuple(map(int, mon))
        out[row[7:]] += int(c) * prod(v[k] for v, k in zip(B, row))
    return {k: Q(c, prod(den)) for k, c in out.items() if c}


def clean(d):
    return {k: v for k, v in d.items() if v}


@cache
def qpart(i, j, c):
    """Terms r^(a/2) (1-r)^(b/2) log(r)^l from the q integral."""
    n = i + j + c
    m = 4 - c
    out = defaultdict(Q)
    for u in range(n + 1):
        for v in range(m + 1):
            z = comb(n, u) * comb(m, v) * (-1) ** (u + m - v)
            h = u + v - 2 - i
            a = 2 * (i + c + m - v)
            b = -2 * (i + j + 5)
            if h:
                out[a, b, 0] += Q(z, h)
                out[a + 2 * h, b, 0] -= Q(z, h)
            else:
                out[a, b, 1] -= z
    return clean(out)


def cap(k):
    return Q(comb(2 * k, k), 4**k)


@cache
def xpart(s):
    if s >= 0:
        return {(2 * (s - k), 2 * k, "P"): comb(s, k) * cap(k) for k in range(s + 1)}
    m = -s
    return {
        (1 - 2 * m, 2 * k, "P"): comb(m - 1, k) * (-1) ** k * cap(k) for k in range(m)
    }


@cache
def ypart(s):
    if s >= 0:
        return {
            (2 * (s - k), 2 * k, "R"): comb(s, k) * Q(2, 2 * k + 1)
            for k in range(s + 1)
        }
    if s == -1:
        return {(-1, -1, "T"): Q(2)}
    m = -s
    out = defaultdict(Q)
    out[-2, 0, "R"] += Q(1, m - 1)
    for (a, b, i), x in ypart(s + 1).items():
        out[a - 2, b, i] += Q(2 * m - 3, 2 * m - 2) * x
    return clean(out)


@cache
def xtpart(l, n):
    """The same powers times pi (P), one (R), or arccos(sqrt(r)) (T)."""
    out = defaultdict(Q)
    for u in range(l + 1):
        for j in range(n + 1):
            c = (-1) ** (l - u + j) * comb(l, u) * comb(n, j) * Q(2, 2 * j + 3)
            for (a, b, i), z in xpart(u - n - 1).items():
                out[a + 2 * (l - u), b - 2 * l, i] += c * z
            for v in range(j + 2):
                for (a, b, i), z in ypart(u + v - n - 1).items():
                    out[a + 2 * (l - u), b + 1 - 2 * l, i] -= (
                        c * z * (-1) ** v * comb(j + 1, v)
                    )
    return clean(out)


def target(pair):
    out = defaultdict(Q)
    for c in [0, 1]:
        for (l, n, i, j, y), v in pair[c].items():
            for (a, b, L), z in qpart(i, j, c).items():
                for (A, B, k), Z in xtpart(l, n).items():
                    out[a + A + 2 * y - 1, b + B, L, k] += v * z * Z
    return clean(out)


def reduced(out):
    X = Pol([0, 1])
    Y = 1 - X
    for I in sorted({(a % 2, b % 2, L, k) for a, b, L, k in out}):
        M = {(a, b): v for (a, b, L, k), v in out.items() if (a % 2, b % 2, L, k) == I}
        A = min(a for a, b in M)
        B = min(b for a, b in M)
        P = sum(
            v * X ** ((a - A) // 2) * Y ** ((b - B) // 2) for (a, b), v in M.items()
        )
        if not P:
            continue
        while not P(0):
            P = P // X
            A += 2
        while not P(1):
            P = P // Y
            B += 2
        yield A, B, I[-2], I[-1], P


# From here encode 1, log(2), pi^2 as the three coefficient slots.
def unit(q):
    return Pol([q])


L = Pol([0, 1])
P2 = Pol([0, 0, 1])


@cache
def Beta(a, b):
    # doubled arguments a,b. divide by pi whenever b odd.
    assert a > 0 and a % 2
    if b == 1:
        if a == 1:
            return unit(1), -2 * L
        x, z = Beta(a - 2, 1)
        return x * Q(a - 2, a - 1), z * Q(a - 2, a - 1) + x * Q(2, (a - 1) ** 2)
    if b == 0:
        if a == 1:
            return 2 * L, -P2 * Q(1, 2)
        x, z = Beta(a - 2, 0)
        return x - unit(Q(2, a - 2)), z + unit(Q(4, (a - 2) ** 2))
    assert b < 0
    x, z = Beta(a, b + 2)
    c = 0
    d = 0
    if b % 2 == 0:
        n = -b // 2
        c = prod(Q(2 * i - a, 2 * i + 2) for i in range(n))
        d = c * sum(Q(2, a - 2 * i) for i in range(n))
    return x * Q(a + b, b) - unit(c * Q(2, b)), z * Q(a + b, b) + (x - unit(d)) * Q(
        2, b
    )


def beta_weight(P, a, b, l):
    return sum(v * Beta(a + 2 * i, b)[l] for i, v in enumerate(P))


def arc(P, m, l):
    assert P.degree() <= m - 2
    X = Pol([0, 1])
    R = P(1 - X)
    B = Pol([v / (m - 1 - i) for i, v in enumerate(R)])
    B -= B(1) * X ** (m - 1)
    H = B(1 - X)
    result = unit(B[m - 1] if not l else -sum(B[i] / (m - 1 - i) for i in range(m - 1)))
    result -= beta_weight(H, 1, 3 - 2 * m, l)
    if l:
        result -= arc(H // X, m - 1, 0)
    return result


def final(R):
    total = Pol([])
    for a, b, l, k, P in R:
        if a % 2 == 0:
            if k == "T":
                assert (a, b, l, "P", -P * Q(1, 2)) in R
                continue
            assert k == "P"
            assert (a, b, l, "T", -2 * P) in R
            total += arc(Pol([0, 1]) ** (a // 2) * P, -b // 2, l)
        else:
            assert (k == "P" and b % 2 == 0) or (k == "R" and b % 2 == 1)
            total += beta_weight(P, a + 2, b + 2, l)
    return total


def run():
    controls = [
        [Q(x, 100) for x in row]
        for row in [
            [99, 99, 99, 98, 98, 50, 50, 50, 95, 2, 10],
            [20, 40, 80, 70, 60, 50, 40, 30, 20, 30, 80],
        ]
    ]
    controls += [
        [Q((17 * i + 3 * j) % 37 + 1, 40) for i in range(9)] + [Q(1, 2 + j), Q(3, 4)]
        for j in range(1, 8)
    ]
    data = {"jacobian_checks": [check(args) for args in controls]}
    W, F = components()
    for flag in [0, 1]:
        moments = [gram(A * W if flag else A) for A in F]
        R = list(reduced(target(moments)))
        output = final(R)
        assert output[1] == 0 and output.degree() == 2
        data["S2" if flag else "bare"] = {
            "moment_counts": list(map(len, moments)),
            "last_integrand": [[a, b, l, k, list(map(str, P))] for a, b, l, k, P in R],
            "one_log2_pi2": list(map(str, output)),
        }
    return data


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

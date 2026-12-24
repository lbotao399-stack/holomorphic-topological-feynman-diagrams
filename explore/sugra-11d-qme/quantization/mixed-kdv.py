"""Checks of the graded slice, Euler variation, remaining shapes and a pole."""

from functools import cache
from itertools import permutations, product

import sympy as s


def tensors():
    # Horizontal labels 0,1,2 on x, 3 on y.
    def sign(p):
        if len(set(p)) < 4:
            return 0
        return (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])

    contractions = {}
    for i, j in product(range(4), repeat=2):
        value = sum(
            sign((3, i, a, b)) * sign((3, j, a, b))
            for a, b in permutations(range(3), 2)
        )
        assert value == 2 * int(i == j < 3)
        if value:
            contractions[i, j] = value
    print("Horizontal contraction", contractions)
    x = s.symbols("x0:3")
    y, z = s.symbols("y z")
    q = sum(i**2 for i in x) / 2
    H = s.Function("H")(z, y)
    b = q + 3 * H / 2
    u = -H.diff(y) / 2
    assert s.expand(3 * u + b.diff(y)) == 0
    assert s.expand(2 * q * u + b * H.diff(y) - 3 * H * H.diff(y) / 2) == 0
    assert sum(b.diff(i, 2) for i in x) == 3
    print("Cubic coefficient 3/2, coefficient of the third derivative 3")


def bounds():
    # j = perturbative order, d = root flags, r = vector flags.
    # B counts KdV vector factors, A all other vector factors.
    # With B at most 1 the symbolic inequalities force j=d.
    j, d, r, A, B = s.symbols("j d r A B")
    w = 2 * j + d + 1 - A - B
    e = 2 * j + (1 + r - A - B) / 2
    spare = 2 * (w + B) + r - 3 * e
    assert s.expand(2 * spare - (1 + 4 * d - 4 * j - A + 3 * B - r)) == 0
    assert s.expand(e - r - spare - (4 * j - 2 * d - 2 * B)) == 0
    # At J, each remaining line or translation vector needs at least
    # one net z covector, and B copies need distinct z derivatives.
    assert (
        s.expand(2 * (w + A + B * (B - 1) / 2 - d + r - e) - ((B - 1) ** 2 + A + r))
        == 0
    )
    print("First variation (B-1)^2 + A + r, higher variations A + r + 4(j-d) + 3(1-B)")


# At a bivalent vertex X denotes an arbitrary vector and H a horizontal
# vector. P denotes a potential and Z a multiple of dz.
rules = [
    {"X": "P", "H": "Z"},  # XXF with external F
    {"X": "X", "H": "H", "P": "P", "Z": "Z"},  # XXF with external X
    {"P": "H"},  # FFF with external F
]


@cache
def branches(left, state, ends, endpoint):
    if len(ends) == 2 and not sum(left):
        final = ends + (state,)
        if final.count("Z") > 1:
            return 0
        return int(sum(t in ("H", "X") for t in final) == 2 * (endpoint == "XXF"))
    count = 0
    if len(ends) < 2:
        count += branches(left, "X", ends + (state,), endpoint)
    for i, n in enumerate(left):
        if n and state in rules[i]:
            nxt = (*left[:i], n - 1, *left[i + 1 :])
            count += branches(nxt, rules[i][state], ends, endpoint)
    return count


def shapes():
    for endpoint, counts in (("XXF", (5, 1, 4)), ("FFF", (6, 1, 3))):
        branches.cache_clear()
        left = branches(counts, "X", (), endpoint)
        assert left == 0
        print("Other endpoint", endpoint, "bivalent counts", counts, "survivors", left)


class Exterior(dict):
    def __add__(self, r):
        if not isinstance(r, Exterior):
            r = scalar(r)
        out = Exterior(self)
        for k, v in r.items():
            out[k] = out.get(k, 0) + v
        return out

    __radd__ = __add__

    def __neg__(self):
        return Exterior({k: -v for k, v in self.items()})

    def __sub__(self, r):
        return self + -r

    def __mul__(self, r):
        if not isinstance(r, Exterior):
            r = scalar(r)
        out = Exterior()
        for k, v in self.items():
            for j, w in r.items():
                if set(k).intersection(j):
                    continue
                sign = (-1) ** sum(x > y for x in k for y in j)
                u = tuple(sorted(k + j))
                out[u] = out.get(u, 0) + sign * v * w
        return out

    __rmul__ = __mul__


def scalar(x):
    return Exterior({(): x})


def ghost(name, i=0):
    return Exterior({((name, i),): 1})


def square():
    a, h, t = [ghost(x) for x in "act"]
    ap, hp, tp = [ghost(x, 1) for x in "act"]
    g = s.symbols("g")
    c = s.Rational(3, 2)
    H = {s.Symbol(f"u{i}_{j}"): (i, j) for i in range(1, 17) for j in range(4)}

    def y(i, j=0):
        return s.Symbol(f"u{i}_{j}")

    def dz(expr):
        out = Exterior()
        for k, v in expr.items():
            if v == 0:
                continue
            p = s.sympify(v)
            out += Exterior(
                {
                    k: sum(
                        p.diff(u) * y(i, j + 1)
                        for u in p.free_symbols
                        if u in H
                        for i, j in [H[u]]
                    )
                }
            )
            for m, (name, order) in enumerate(k):
                out += (
                    Exterior({k[:m]: v})
                    * ghost(name, order + 1)
                    * Exterior({k[m + 1 :]: 1})
                )
        return out

    @cache
    def qodd(name, i):
        if i:
            return dz(qodd(name, i - 1))
        return {
            "a": -a * ap,
            "c": -a * hp - h * ap * s.Rational(1, 2) - h * t * c * y(1),
            "t": -a * tp + ap * t * c,
        }[name]

    @cache
    def qeven(i, j=0):
        if j:
            return dz(qeven(i, j - 1))
        b = sum(s.binomial(i + 1, k) * y(k) * y(i + 1 - k) for k in range(1, i + 1)) / 2
        return (
            -a * y(i, 1)
            - ap * y(i) * s.Rational(i + 2, 2)
            - h * y(i + 1)
            - t * (c * b + 3 * g * y(i + 3))
        )

    def q(expr):
        out = Exterior()
        for k, v in expr.items():
            p = s.sympify(v)
            for u in p.free_symbols:
                if u in H:
                    out += qeven(*H[u]) * Exterior({k: p.diff(u)})
            for m, f in enumerate(k):
                out += (
                    Exterior({k[:m]: v * (-1) ** m})
                    * qodd(*f)
                    * Exterior({k[m + 1 :]: 1})
                )
        return out

    for expr in [qodd(n, 0) for n in "act"] + [qeven(i, 0) for i in range(1, 9)]:
        err = {k: s.expand(v) for k, v in q(expr).items() if s.expand(v)}
        assert not err, err
    print("Square zero on all three profiles and derivatives 1 through 8 of H")


def pole():
    u = s.symbols("u0:8")

    def burgers(i):
        return (
            sum(s.binomial(i + 1, j) * u[j] * u[i + 1 - j] for j in range(1, i + 1)) / 2
        )

    def lift(f):
        return sum(f.diff(u[i]) * burgers(i) for i in range(1, 5)) - u[1] * f

    v = u[4] / u[1] ** 3 - 5 * u[2] * u[3] / u[1] ** 4 + 5 * u[2] ** 3 / u[1] ** 5
    assert s.cancel(lift(1 / u[1])) == -2
    assert s.cancel(lift(v) - u[4] / u[1] ** 2) == 0
    print("Simple pole, classical term -2, first Bianchi remainder 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    tensors()
    bounds()
    shapes()
    pole()
    square()

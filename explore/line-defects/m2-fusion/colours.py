"""M2 heat coefficients in a defining oscillator module, arbitrary matrix rank."""

import sys
from collections import defaultdict
from importlib import import_module
from itertools import permutations
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(
    0, str(HERE / "../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket")
)
heat = import_module("endpoint")
K, beta, g, e = sp.symbols("K beta epsilon_1 e")
alpha = beta / 2 + K * g / 4


def rotation(word):
    return min(word[i:] + word[:i] for i in range(len(word))) if word else ""


def surface(c):
    n, d = sp.cancel(c).as_numer_denom()
    assert not d.has(e)
    return sp.factor(sp.rem(n, e**2 - beta * (beta + K * g), e) / d)


class Colour:
    """Open matrix word, with a multiset of closed trace words."""

    def __init__(self, word=None):
        self.words = defaultdict(lambda: 0)
        if word is not None:
            self.words[word, ()] = 1

    def __add__(self, other):
        out = Colour()
        for table in [self.words, other.words]:
            for w, v in table.items():
                out.words[w] += v
        return out

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, c):
        out = Colour()
        for w, v in self.words.items():
            out.words[w] += c * v
        return out

    def __mul__(self, other):
        out = Colour()
        for (x, traces), c in self.words.items():
            for (y, extra), d in other.words.items():
                out.words[x + y, tuple(sorted(traces + extra))] += c * d
        return out

    def trace(self):
        out = Colour()
        for (x, ts), c in self.words.items():
            out.words["", tuple(sorted((*ts, rotation(x))))] += c
        return out

    def contract(self, label):
        out = Colour()
        for (w, ts), c in self.words.items():
            parts = [w, *ts]
            assert (
                "".join(parts).count(label) == 1
                and "".join(parts).count(label.lower()) == 1
            )
            i, j = (
                next(t for t, u in enumerate(parts) if a in u)
                for a in (label, label.lower())
            )
            if i == j:
                x = parts[i]
                p, q = sorted([x.index(label), x.index(label.lower())])
                parts[i] = x[:p] + x[q + 1 :]
                parts.append(x[p + 1 : q])
            else:
                # At least one of the two positions is a trace.
                if j == 0:
                    i, j = j, i
                src = parts[j]
                sym = label if label in src else label.lower()
                r = src.index(sym)
                parts[i] = parts[i].replace(sym.swapcase(), src[r + 1 :] + src[:r])
                parts.pop(j)
            out.words[parts[0], tuple(sorted(map(rotation, parts[1:])))] += c
        return out

    def reduce(self):
        terms = defaultdict(lambda: 0)
        for (w, ts), coef in self.contract("A").contract("B").words.items():
            if any(t in {"X", "Y"} for t in ts):
                continue
            terms[w, tuple(t for t in ts if t)] += coef * K ** ts.count("")
        return {k: surface(c) for k, c in terms.items() if surface(c)}

    def coefficient(self, mode="XY"):
        table = self.reduce()
        c = table.get((mode, ()), 0)
        expected = {(mode, ()): c} if c else {}
        if mode == "XY" and c:
            expected["YX", ()] = -c
        assert table == expected, table
        return c


A, B, a, b, X, Y = map(Colour, "ABabXY")


def bracket(x, y):
    return x * y - y * x


def symmetric(x, y):
    return x * y + y * x


def vertex(x, y):
    # y is traceless.
    return alpha * symmetric(x, y) + ((e - 2 * alpha) / K) * (
        x.trace() * y + (x * y).trace()
    )


def line(x):
    return x + ((e / beta - 1) / K) * x.trace()


def triangle():
    x, y = line(a), line(b)
    F0 = (bracket(A, X) * bracket(Y, B)).trace()
    F1 = (vertex(A, X) * bracket(Y, B) + bracket(A, X) * vertex(B, Y)).trace()
    first = (F0 * bracket(x, y)).coefficient()
    second = (F1 * symmetric(x, y)).coefficient()
    assert first == K and surface(second - 2 * K * alpha - 2 * g) == 0
    mix0 = ((A * bracket(Y, B)).trace() * bracket(x, y)).coefficient("Y")
    mix1 = ((A * vertex(B, Y)).trace() * symmetric(x, y)).coefficient("Y")
    assert mix0 == 2 * K and surface(mix1 - 2 * K * alpha - 2 * g) == 0
    scalar = ((A * B).trace() * symmetric(x, y)).coefficient("")
    assert surface(scalar - 2 * K - 2 * g / beta) == 0
    print("triangle, two traceless", first, second)
    print("triangle, one scalar", mix0, mix1)
    print("triangle, two scalars", scalar)
    # Chamber 1/2. Integral of a or 1-a-b is 1/6. Integral of ab or a(1-a-b) is 1/24.
    return (
        g * (beta * first / 2 + second) / 12,
        g * e * (beta * mix0 / 2 + mix1) / 48,
        g * e**2 * scalar / 48,
    )


def tree(colours, order):
    x, y, z = (colours[i] for i in order)
    return x * y * z


def cycles():
    plain, mixed = Colour(), Colour()
    # All three assignments in the square, including the one vanishing
    # before inserting the first derivative vertex.
    for shape, perm in [((1, 3, 2), (0, 1)), ((1, 3, 2), (1, 0)), ((2, 2, 2), (0, 1))]:
        s, areas, _ = heat.integrand(False, shape, perm)
        u, v, w = heat.A
        density = sp.cancel(s / (u * v * w**2 * (u + v + w)))
        weight = heat.integ(heat.convert(density), shape, -1)
        extra = heat.integ(
            heat.convert(sp.expand(density * areas[1 + perm[0]])), shape, -1
        )
        if shape == (1, 3, 2):
            first, second = [(X, Y), (Y, X)][perm[0]]
            rhs = bracket(A, bracket(first, bracket(second, B)))
        else:
            rhs = bracket(bracket(X, A), bracket(Y, B))
        scalar = bracket(A, bracket(Y, B))
        plain += weight * (bracket(a, b) * rhs)
        mixed += extra * (bracket(a, b) * scalar)
        print("square", shape, perm, weight, extra)
    plain, mixed = plain.coefficient(), mixed.coefficient("Y")
    assert plain == K**2 / 240 and mixed == K**2 / 480
    print("square totals", plain, mixed)

    totals = [[Colour() for _ in range(3)] for _ in range(2)]
    for perm in permutations(range(3)):
        shape = (2, 2, 1)
        s, areas, _ = heat.integrand(True, shape, perm)
        assert sp.expand(s + heat.a * heat.b * heat.c * heat.u * heat.v) == 0
        order = tuple(perm.index(i) for i in [2, 1, 0])
        m = order[1]
        weights = []
        for j, first in enumerate([bracket(a, X), a]):
            col = tree([first, bracket(b, Y), bracket(A, B)], order)
            density = heat.u * heat.v * (areas[1] if j else 1)
            weight = heat.integ(heat.convert(sp.expand(density)), shape, m)
            totals[j][m] += weight * col
            weights.append(weight)
        print("tree path order", order, *weights)
    totals = [
        [col.coefficient("XY" if not j else "Y") for col in row]
        for j, row in enumerate(totals)
    ]
    for j, t in enumerate(totals):
        print("tree by middle path", j, *map(sp.factor, t))
    assert surface(sum(totals[0]) + (K**2 + 5) / 120) == 0
    assert surface(sum(totals[1])) == 0
    return g**2 * (plain + sum(totals[0])), g**2 * e * (mixed + sum(totals[1]))


def main():
    t, m, s = triangle()
    p, q = cycles()
    J2 = beta**2 / 8 + t + p
    mixed = e * beta**2 / 24 + m + q
    scalar = (e**2 * beta / 24 + s) * beta / e
    for name, target, want in [
        ("traceless", J2, e**2 / 8 + (3 * K**2 + 10) * g**2 / 80),
        ("mixed", mixed, e * J2 / 3),
        ("scalar", scalar, e * (e**2 + g**2) / 24),
        ("triple trace", (scalar - mixed) / K**2, -e * g**2 / 80),
    ]:
        assert surface(target - want) == 0
        print(name, surface(target))
    # Reverse the triangle, reverse each h=2 sector, omit the scalar
    # triangle, or use the unrescaled colour map on its two probes.
    wrong = [
        surface(J2 - 2 * t - e**2 / 8 - (3 * K**2 + 10) * g**2 / 80),
        surface(J2 - 2 * p - e**2 / 8 - (3 * K**2 + 10) * g**2 / 80),
        surface(mixed - 2 * q - e * J2 / 3),
        surface(e * beta**2 / 24 - e * (e**2 + g**2) / 24),
        surface(
            (e**2 * beta / 24 + g * e**2 * K / 24) * beta / e - e * (e**2 + g**2) / 24
        ),
    ]
    assert all(v != 0 for v in wrong)
    print("nonzero controls", len(wrong))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()

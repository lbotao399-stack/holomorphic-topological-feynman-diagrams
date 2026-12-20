"""Two abelian factors. Ordered tensor products and a direct mixed primitive."""

from fractions import Fraction
from functools import cache
from itertools import product

from operators import Poly, atom, bm, bp, gm, gp, product1, q0, q1

A = gp * gm
B = bp * bm
first = product1(A, B)


def sign(key):
    return (-1) ** key[1].bit_count()


class Tensor(dict):
    def add(self, key, value):
        val = self.get(key, 0) + value
        if val:
            self[key] = val
        else:
            self.pop(key, None)

    def __add__(self, other):
        result = Tensor(self)
        for k, v in other.items():
            result.add(k, v)
        return result

    def __rmul__(self, n):
        result = Tensor()
        for k, v in self.items():
            result.add(k, n * v)
        return result

    def __sub__(self, other):
        return self + (-1) * other

    def exchanged(self):
        return Tensor(
            {
                (y, x): (-v if sign(x) == sign(y) == -1 else v)
                for (x, y), v in self.items()
            }
        )

    def sym(self):
        return self + self.exchanged()

    def image(self, op):
        result = Tensor()
        for (x, y), v in self.items():
            for t, c in op(Poly({x: 1})).items():
                result.add((t, y), v * c)
            for t, c in op(Poly({y: 1})).items():
                result.add((x, t), sign(x) * v * c)
        return result


def tensor(a, b):
    return Tensor({(x, y): v * w for x, v in a.items() for y, w in b.items()})


@cache
def sector(kind, ghost, scalar):
    if kind == "F":
        assert not ghost
        return A.shift(scalar) * B
    plus = gp.shift(scalar) * bp
    minus = gm.shift(scalar) * bm
    if kind == "D":
        assert not ghost
        return plus - minus
    assert kind == "T" and ghost
    return atom("c" + ghost) * (plus + minus)


def polarized(kinds, *brackets):
    out = Tensor()
    for order in product((1, 2), repeat=len(brackets)):
        ds = {j: "" for j in "klxy"}
        for (left, right), idx in zip(brackets, order, strict=True):
            ds[left] += str(idx)
            ds[right] += str(3 - idx)
        u = sector(kinds[0], ds["k"], ds["x"])
        v = sector(kinds[1], ds["l"], ds["y"])
        out += (-1) ** order.count(2) * tensor(u, v)
    return out


def replay():
    bare = tensor(A * B, A * B)
    separated1 = tensor(first, A * B).sym()
    separated2 = tensor(first, first)
    mixed1 = separated1 - polarized("TF", "ky").sym()
    mixed2 = Tensor()
    for i, j in product("lxy", "kxy"):
        factor = Fraction((1 if i == "l" else 2) * (1 if j == "k" else 2), 6)
        mixed2 += factor * polarized("TT", "k" + i, "l" + j)
    assert mixed1 != separated1 and mixed2 != separated2
    print("combined product support", *[len(t) for t in (bare, mixed1, mixed2)])
    assert not bare.image(q0)
    for one, two in ((mixed1, mixed2), (separated1, separated2)):
        assert not (bare.image(q1) + one.image(q0))
        assert not (one.image(q1) + two.image(q0))
        assert not two.image(q1)
    print("both cochains closed")
    theta1 = polarized("DF", "xy").sym()
    f = (
        polarized("DT", "lx", "lx")
        + 4 * polarized("DT", "lx", "ly")
        - 2 * polarized("DT", "lx", "xy")
        - 8 * polarized("DT", "ly", "xy")
    )
    theta2 = Fraction(1, 12) * f.sym()
    print("cochain differences", len(mixed1 - separated1), len(mixed2 - separated2))
    print("mixed primitive support", len(theta1), len(theta2))
    print(
        "primitive image support at second order",
        len(theta1.image(q1)),
        len(theta2.image(q0)),
    )
    r1 = mixed1 - separated1 - theta1.image(q0)
    r2 = mixed2 - separated2 - theta1.image(q1) - theta2.image(q0)
    r3 = theta2.image(q1)
    print("residuals", len(r1), len(r2), len(r3))

    assert not r1 and not r2 and not r3


if __name__ == "__main__":
    replay()

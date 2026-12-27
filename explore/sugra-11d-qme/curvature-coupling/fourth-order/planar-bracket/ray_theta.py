"""Two saturated theta moments on every open real four-wave chamber."""

from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

base = Path(__file__).resolve().parent
theta = run_path(str(base / "reduced.py"))
shape133 = (1, 3, 3)


def integral(shape, f):
    x = theta["integral"](shape, f)
    return F(int(x.numerator), int(x.denominator))


def geometry(shape, order, X, Y):
    # Z=1, (x,y,z)=(1,X+Y+1,Y+1).
    return theta["geometry"](shape, order, theta["finite_waves"](-X - Y - 1, -Y - 1))


def saturated(shape):
    """At X=Y=Z=1 the maximizing polygon word is unique."""
    for order in theta["ORDERS"]:
        _, areas = geometry(shape, order, 1, 1)
        # An identity at all positive lengths is an identity in these six
        # independent parameters. Test it as a polynomial, not at one point.
        for eps in product((-1, 1), repeat=6):
            if sum(e * a for e, a in zip(eps, areas, strict=True)) == 4:
                yield order, eps


def main():
    assert not list(saturated((2, 2, 3)))
    rows = list(saturated(shape133))
    assert len(rows) == 8 and len({o for o, s in rows}) == 8
    assert integral(shape133, theta["RING"].constant(1)) == F(1, 80)
    print("theta saturation, 133 and 223", len(rows), 0)
    # Triangular mesh unisolvent for total degree two in X,Y at Z=1.
    samples = [(i, j) for i in range(1, 4) for j in range(1, 5 - i)]
    assert len(samples) == 6
    classes = {1: [], -1: []}
    for order, eps in rows:
        labels = set()
        for X, Y in samples:
            L = X + 2 * Y + 1
            p = Y * (X + Y + 1)
            q = (X + Y) * (Y + 1)
            det, areas = geometry(shape133, order, X, Y)
            assert sum(e * a for e, a in zip(eps, areas, strict=True)) == L
            coeff = theta["sign"](order) * prod(eps) * det
            assert coeff in (q, -p)
            labels.add(1 if coeff == q else -1)
            moment = 80 * integral(shape133, sum(a * a for a in areas))
            first, second = (p, q) if coeff == q else (q, p)
            assert (
                moment
                == F(475, 1134) * L**2 - F(71, 1134) * first - F(169, 252) * second
            )
        (label,) = labels
        classes[label].append(order)
        print(
            "assignment", *order, "signs", *eps, "weight", "q" if label == 1 else "-p"
        )
    assert len(classes[1]) == len(classes[-1]) == 4
    c = F(475, 1134) / 20
    e = F(169, 252) / 20
    assert (c, e) == (F(95, 4536), F(169, 5040))
    assert c - e / 2 == F(379, 90720) > 0
    print("sum of squares moment over q-p, L^2 and p+q", c, -e)

    # Lower estimate L2>1/300 from planar-rank.md, checked with a rational
    # upper bound for pi using Machin's identity.
    def atan(k, n):
        return sum(F((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(n))

    pi_upper = 16 * atan(5, 15) - 4 * atan(239, 6)
    lower = F(1, 300)
    assert F(383723, 1701000) - F(130727, 5806080) * pi_upper**2 > lower
    first = 4 * lower - F(2, 5) * c
    second = F(2, 5) * e - 2 * lower - F(1, 100)
    assert second == -F(41, 12600) < 0
    assert first + second / 2 == F(151, 45360) > 0
    print("tree plus two loops over (q-p)L^2 strictly above", first + second / 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()

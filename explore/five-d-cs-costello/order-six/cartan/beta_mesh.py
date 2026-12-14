"""A full product-beta bound and comparisons for every admissible shape profile."""

from functools import cache
from math import prod
from flint import arb, ctx
from fractions import Fraction as F
import json
import riesz_mesh as rm

ctx.prec = 160
q = arb(15) / 2


def floor(x):
    return int(x.floor().unique_fmpz())


@cache
def factors(a):
    assert 1 <= a <= 7
    d = a / q
    x = arb(a).gamma() * (q - a).gamma() / q.gamma()
    x /= d**a * (1 - d) ** (q - a)
    # psi'(a) + psi'(15/2-a) via the two starting values and the recurrence.
    v = 2 * arb.pi() ** 2 / 3
    v -= sum(arb(1) / j**2 for j in range(1, a))
    v -= sum(arb(4) / (2 * j + 1) ** 2 for j in range(7 - a))
    assert v > 0
    return x, 1 / v, arb(a).gamma() / arb(a) ** a


def profiles(m, n=45, a=1):
    if m == 0:
        if n == 0:
            yield ()
        return
    for j in range(a, 8):
        if j * m <= n <= j + 7 * (m - 1):
            for k in profiles(m - 1, n - j, j):
                yield (j, *k)


def prices(a):
    x, z, y = zip(*(factors(j) for j in a))
    original = prod(y) * arb(prod(range(45, 51))) ** q / arb(45).gamma()
    return prod(x) * (sum(z) / (2 * arb.pi() * arb(1).exp())).sqrt(), original


def check():
    out = []
    for n in (15, 16, 17):
        row = []
        for a in profiles(n):
            x, y = prices(a)
            row.append((floor(10**8 * x / y), a))
        lo = min(row)
        hi = max(row)
        assert lo[0] > 10**8
        out.append(dict(edges=n, profiles=len(row), minimum_floor=lo, maximum_floor=hi))
    m = rm.calculate()
    a = [1 + ((m["key"] >> (3 * i)) & 7) for i in range(17)]
    c = rm.pilot
    U = rm.tree(list(range(7)), dict(zip(rm.edges, map(F, c), strict=True)))
    assert U == m["tree"]
    mode = prod(arb(v) ** s for s, v in zip(a, c)) / (rm.ball(U) ** q)
    x, y = prices(a)
    scale = m["scale"]
    assert floor(scale * y * mode) == m["lower"]
    return dict(
        ratio_units="1e-8",
        profiles=out,
        control=dict(
            key=m["key"],
            scale=scale,
            dirichlet=m["lower"],
            beta=floor(scale * x * mode),
            upper=m["upper"],
        ),
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))

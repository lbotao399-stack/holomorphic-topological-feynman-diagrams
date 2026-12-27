"""Exact constants and low-order checks for absolute convergence."""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial, prod
from pathlib import Path

import sympy as sp

here = Path(__file__).resolve().parent


def graph(r):
    return Q(
        prod(range(1, 12 * r + 2, 2)),
        16 * 6 ** (4 * r - 2) * factorial(4 * r - 2) * factorial(2 * r),
    )


def positive(p, r):
    return all(x >= 0 for x in sp.Poly(sp.expand(p), r).all_coeffs())


def all_orders():
    assert graph(1) == Q(15015, 256) < 59
    x = sp.symbols("x")
    r = x + 1
    divisors = (4 * r - 1, 4 * r, 4 * r + 1, 4 * r + 2, 2 * r + 1, 2 * r + 2)
    for i, v in enumerate(divisors):
        assert positive((5 if i < 4 else 8) * v - (12 * r + 3 + 2 * i), x)
    assert 5**4 * 8**2 < 31 * 6**4
    print("graph bound q1", graph(1), "ratio at most", Q(5**4 * 8**2, 6**4))
    tau = sp.symbols("tau")
    waves = ((-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1))
    assert not any(map(sum, zip(*waves, strict=True)))
    assert all(
        not (a - 2 * b).diff(tau) if isinstance(a - 2 * b, sp.Basic) else True
        for a, b in waves
    )
    dets = [sp.expand(a * d - b * c) for (a, b), (c, d) in combinations(waves, 2)]
    assert max(abs(sp.diff(z, tau)) for z in dets) == 2
    print("tree pair areas", *dets)

    def d2(r):
        return 8 * (2 * r) ** 2 * ((2 * r) ** 2 - 1) / sp.Integer(3)

    assert 16 <= d2(1) == 32
    assert positive(d2(r) - 16 * r**2, x) and positive(20 * d2(r) - d2(r + 1), x)
    # Check the extremal derivative at the left endpoint of [0,1/2].
    for j in range(1, 21):
        p = sp.Poly(sp.chebyshevt(2 * j, 1 - 4 * tau), tau)
        assert -p.nth(1) == 16 * j * j and p.nth(2) == d2(j)
    print("kernel factor at r=1", d2(1), "successive ratio at most", 20)
    k = x + 1
    assert positive(2 * 2 * (2 * k + 1) - (2 + 4 * (2 * k - 1)), x)
    assert positive((2 * k * (2 * k + 1)) ** 3 - 6**3 * k**2, x)
    alpha = Q(384 * 32 * 59, 4 * 100**3)
    total = Q(1, 2) + 2 * alpha / (1 - alpha)
    assert total == Q(24121, 25586) < 1
    print("loop ratio", alpha, "majorant", total)


def low_orders():
    raw = (here / "reduced.log").read_text().split("d^(k-3) V\n")[1].splitlines()
    terms = {int(k): Q(v) for k, _, v in map(str.split, raw)}
    (line,) = [
        t
        for t in (here / "soft_distinct.log").read_text().splitlines()
        if t.startswith("u6 ")
    ]
    a, b = map(Q, line.split()[1:])
    assert a > 0 > b
    # Triangle inequality without a small difference of near-cancelling periods.
    for k in range(7):
        norm = Q(3**k, factorial(2 * k + 1))
        if k >= 3:
            norm += abs(terms[k]) / 2 ** (k - 3) / 100**3
        if k == 6:
            norm += (a - 10 * b) / 100**6
        assert norm**3 * factorial(k) ** 2 <= 1
    print("full polynomial checks 0 through 6")
    # Weighted labelled graph counts relative to unrestricted pairing.
    import json

    root = here.parents[4]
    for j, path in enumerate(
        (
            root / "deepen/o3/higher_orders/four-loop-graphs.json",
            root / "explore/five-d-cs-costello/order-six/census/graphs_10.json",
        ),
        2,
    ):
        rows = json.loads(path.read_text())
        count = sum(Q(24, g["aut"]) for g in rows)
        assert count < graph(j) * factorial(2 * j)
        print("loops", 2 * j, "graphs", len(rows), "inverse symmetry sum", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    all_orders()
    low_orders()

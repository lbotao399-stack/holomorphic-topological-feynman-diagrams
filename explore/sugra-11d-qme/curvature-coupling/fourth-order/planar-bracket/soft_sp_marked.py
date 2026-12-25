"""Marked cubic soft coefficient of the three series-parallel four-loop graphs.

One nonsoft vertex area is cubed and the nine choices are summed. At the
cubic soft order no area other than the soft one is differentiated, so the
marked integrand is the unmarked one times the sum of the nine squared
nonsoft areas. The areas are homogeneous of degree zero in the lengths, so
the resistance-chart moments apply unchanged.
"""

import sys
from fractions import Fraction as F
from itertools import permutations
from math import prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_sp as base  # noqa: E402
from soft_sp import Graph, brute, sign, sp, sympy  # noqa: E402


def marked_factors(i, j):
    factors, shapes = base.data(i, j)
    areas = factors[:-1]
    assert len(areas) == 10
    mark = sum(a * a for v, a in enumerate(areas) if v != 6 + j)
    return factors[:-1] + [mark, factors[-1]], shapes


def integrate(i, j):
    """soft_sp.integrate_factors with the additional squared-area factor."""
    factors, shapes = marked_factors(i, j)
    D = factors.pop()
    u, v = sp.u, sp.v
    ua = u * u if shapes[0] == (1, 3) else -u * (1 - u)
    ub = v * v if shapes[1] == (1, 3) else -v * (1 - v)
    D = D // (ua * ub)
    factors.extend([D, ua, ub])
    for k in [2, 3]:
        f = [p for p in factors if p.degrees()[k]]
        factors = [p for p in factors if not p.degrees()[k]]
        x = prod(f)
        out = {}
        for powers, c in x.terms():
            a = list(powers)
            b = base.beta(int(a[k]))
            a[k] = 0
            key = tuple(a)
            out[key] = out.get(key, base.fmpq(0)) + c * base.fmpq(b.numerator, b.denominator)
        factors.append(sp.CTX.from_dict(out))
    x = prod(sorted(factors, key=len))
    return base.evaluate(x, shapes)


def validate(i):
    """Thirteen-edge currents at the chart point, all 24 assignments."""
    a, b, u, v, x, y, _, _, m, n, h, k = base.at
    coords = sympy.symbols("t:12")
    edges, times = sp.chart_times(i, coords)
    times = sp.chart_times(i, base.at)[1]
    G = Graph(10, edges)
    _, shapes = base.data(i, 0)
    ua = u**2 if shapes[0] == (1, 3) else -u * (1 - u)
    ub = v**2 if shapes[1] == (1, 3) else -v * (1 - v)
    D = F((-1 if i == 0 else 1) * 3, 4) * ua * ub * (m - n) * (h - k)
    static = [(0, 0), (1, 0), (0, 1), (-1, -1)]
    delta = [(-2, -1), (0, 0), (0, 0), (2, 1)]
    half = sp.ribbon.local_orders(10, edges, list(range(6, 10)))
    P = sp.ribbon.orientation_sign(10, edges, list(range(6, 10)))
    sums = [F(0)] * 4
    for perm in permutations(range(4)):
        j = perm.index(0)
        src = [static[q] for q in perm]
        eps = [delta[q] for q in perm]
        y0 = brute.currents(G, times, [(0, 0)] * 6 + src)
        z = []
        for vi, slots in enumerate(half):
            inc = [
                (eps[vi - 6] if vi == 6 + j else src[vi - 6])
                if s[0] == "x"
                else sp.mul(1 if s[2] else -1, y0[s[1]])
                for s in slots
            ]
            z.append(sp.cross(inc[0], inc[1]))
        mark = sum(w * w for vi, w in enumerate(z) if vi != 6 + j)
        sums[j] += D * sign(perm) * P * prod(z) * mark * sp.cross(eps[j], src[j ^ 1]) ** 2
    for j, out in enumerate(sums):
        value = prod(
            sp.fraction(f(*(base.fmpq(q.numerator, q.denominator) for q in base.at)))
            for f in marked_factors(i, j)[0]
        )
        assert out == value and out
    print("marked 13-edge density and 24 assignments checked for graph", i, flush=True)


if __name__ == "__main__":
    assert __debug__
    total = F(0)
    for i in range(3):
        validate(i)
        subtotal = F(0)
        for j in range(4):
            val = integrate(i, j)
            print(i, j, val, flush=True)
            subtotal += val
        val = subtotal / sp.GRAPHS[i]["aut"]
        print("graph", i, val, flush=True)
        total += val
    print("marked sum in units of pi squared", total)

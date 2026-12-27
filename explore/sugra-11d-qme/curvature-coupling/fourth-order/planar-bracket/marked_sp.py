"""Once-marked four-loop soft term for the three series-parallel graphs."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import lcm, prod
from pathlib import Path

from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_core
import soft_sp as ss

SP = F(163698366721135297, 745480362206445308124842160000000)


@cache
def interpolation():
    nodes = range(-8, 9)
    inverse = fmpq_mat([[t**n for n in range(17)] for t in nodes]).inv()
    rows = [list(map(ss.sp.fraction, row)) for row in inverse.tolist()[:4]]
    for k, row in enumerate(rows):
        for p in range(17):
            assert sum(c * t**p for c, t in zip(row, nodes, strict=True)) == (p == k)
    return rows


def original(i, times):
    """Unmarked and marked cubic numerators on the original thirteen edges."""
    den = lcm(*(t.denominator for t in times))
    sc = soft_core.Soft(i, [int(t * den) for t in times])
    sc.direct()
    lower, marked_lower = [0] * 4, [0] * 4
    unmarked, marked = [0] * 4, [0] * 4
    rows = interpolation()
    for order in permutations(range(4)):
        j = order.index(0)
        sign = sc.shuffle * soft_core.sign(order)
        values = [[] for _ in range(11)]
        for t in range(-8, 9):
            p = [(-2 * t, -t), (1, 0), (0, 1), (2 * t - 1, t - 1)]
            b, z = sc.factors(sc.flow([p[h] for h in order]))
            base = sign * b * prod(z)
            values[0].append(base)
            for h, v in enumerate(z):
                values[h + 1].append(base * v * v)
        for h, seq in enumerate(values):
            a, b, c, d = [
                sum(t * w for t, w in zip(seq, row, strict=True)) for row in rows
            ]
            assert not a and not b
            if not h:
                lower[j] += c
                unmarked[j] += d
            else:
                if h == 7 + j:
                    assert not c and not d
                marked_lower[j] += c
                marked[j] += d
    assert not any(lower) and not any(marked_lower)
    assert sum(unmarked) == sc.soft()
    return (
        F(sc.U, den**4),
        [v / den**49 for v in unmarked],
        [v / den**57 for v in marked],
    )


def validate(i):
    ss.validate(i)
    _, times = ss.sp.chart_times(i, ss.at)
    U, base, actual = original(i, times)
    at = tuple(fmpq(z.numerator, z.denominator) for z in ss.at)
    for j in range(4):
        marks, _ = ss.data(i, j)
        assert base[j]
        squares = sum(
            ss.sp.fraction(z(*at)) ** 2 for h, z in enumerate(marks[:10]) if h != 6 + j
        )
        assert actual[j] == U**2 * base[j] * squares
    print("marked product, all 24 orders and ten sites checked", i, flush=True)


def integrate_share(poly, slot):
    if slot is None:
        return poly
    ctx = ss.sp.CTX
    name = ctx.names()[slot]
    variable = ctx.gens()[slot]
    answer = ctx.constant(0)
    power = 0
    while poly:
        f0 = poly.subs({name: 0})
        ratio = ss.beta(power)
        answer += f0 * fmpq(ratio.numerator, ratio.denominator)
        poly = (poly - f0) // variable
        power += 1
    return answer


def tails(poly, shapes):
    # Eliminate the four tail variables before converting the remaining
    # coefficients to Python. On an ordered path the upper limit is m.
    for j, shape in [(10, shapes[1]), (8, shapes[0])]:
        names = poly.context().names()
        poly = poly.integral(j + 1)
        if shape == (1, 3):
            target = fmpq_mpoly_ctx.get(names[: j + 1])
            mapping = {k: min(j, k) for k in range(j + 2)}
            poly = poly.project_to_context(target, mapping=mapping)
        else:
            assert shape == (2, 2)
            poly = poly.subs({names[j + 1]: 1})
        poly = poly.integral(j).subs({names[j]: 1})
        poly = poly.project_to_context(fmpq_mpoly_ctx.get(names[:j]))
    return poly.project_to_context(ss.sp.CTX)


def integrate(i, j):
    marks, shapes = ss.data(i, j)
    D = marks.pop()
    u, v = ss.sp.u, ss.sp.v
    ua = u * u if shapes[0] == (1, 3) else -u * (1 - u)
    ub = v * v if shapes[1] == (1, 3) else -v * (1 - v)
    base, marked = [], []
    for k, factor in [(2, ua), (3, ub), (None, D // (ua * ub))]:

        def belongs(z, k=k):
            pu, pv = z.degrees()[2:4]
            assert not (pu and pv)
            return (2 if pu else 3 if pv else None) == k

        group = [(v, z) for v, z in enumerate(marks) if belongs(z)]
        bare = factor * prod(z for _, z in group)
        insertion = sum(z * z for v, z in group if v != 6 + j)
        base.append(integrate_share(bare, k))
        marked.append(integrate_share(bare * insertion, k))
    val = sum(marked[k] * prod(base[h] for h in range(3) if h != k) for k in range(3))
    return ss.evaluate(tails(val, shapes), ((2, 2), (2, 2)))


def check_moments(i):
    _, shapes = ss.data(i, 0)
    poly = ss.sp.CTX.from_dict(
        {
            tuple((j * (2 * k + 1) + k) % 17 for k in range(12)): fmpq((-1) ** j, j + 1)
            for j in range(17)
        }
    )
    integrated = tails(integrate_share(integrate_share(poly, 2), 3), shapes)
    assert ss.evaluate(integrated, ((2, 2), (2, 2))) == ss.sp.integrate(poly, shapes)


def run():
    total = F(0)
    for i in range(3):
        validate(i)
        check_moments(i)
        values = []
        for j in range(4):
            value = integrate(i, j)
            values.append(value)
            print(i, j, value, flush=True)
        assert values[0] == values[1] and values[2] == values[3]
        if i != 1:
            assert values[0] == values[2]
        graphs = sum(values) / ss.sp.GRAPHS[i]["aut"]
        total += graphs
        print("graph", i, graphs, flush=True)
    assert total == SP
    print("sum in units of pi squared", total)


if __name__ == "__main__":
    assert __debug__
    run()

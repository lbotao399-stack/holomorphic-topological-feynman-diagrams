"""Independent rational test of the incoming two-wave differential via one polynomial."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import factorial, perm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "normal" / "five-witness.py"
W = run_path(str(BASE))
WEIGHT = (10, -1, -2)


@cache
def entry(field, component, degree):
    # v=(P_2,-P_1,0). Pair the homogeneous vector at v with P or Q=e^3.
    out = []
    for (i, j, k, h), value in W["expansion"](field):
        if k or i + j != degree:
            continue
        powers = [j, i, 0]
        if component == 1:
            powers[h] += 1
        elif h != 2:
            continue
        out.append((tuple(powers), (-1) ** j * value))
    return out


@cache
def polynomial(inputs):
    # det(M) Q(U) P(V) = P_2^2 for U=e_3, V=e_2, t=e^1.
    out = defaultdict(Fraction)
    for order in permutations(range(4)):
        sign = (-1) ** sum(
            order[i] > order[j] for i in range(4) for j in range(i + 1, 4)
        )
        terms = {(0, 2, 0): sign}
        for slot, index in enumerate(order):
            row = entry(inputs[index], slot % 2 + 1, 2 + slot // 2)
            product = defaultdict(Fraction)
            for power, value in terms.items():
                for exp, coeff in row:
                    product[W["add"](power, exp)] += value * coeff
            terms = product
        for power, value in terms.items():
            assert sum(power) == 14
            out[power] += value
    return out


def derivative(poly, i, j, k):
    # At P=e^2.
    return (
        factorial(i)
        * factorial(k)
        * sum(
            value * perm(q, j) for (p, q, r), value in poly.items() if p == i and r == k
        )
    )


def first_action(inputs):
    result = 0
    for slot, x in enumerate(inputs):
        if sum(x[:3]) != 2:
            continue
        phi = polynomial(inputs[:slot] + inputs[slot + 1 :])
        for (a, b, c, index), value in W["expansion"](x):
            if index == 1:
                result += (-1) ** (slot + 1) * value * derivative(phi, a, b, c)
            elif index == 2 and c:
                result -= (-1) ** (slot + 1) * value * c * derivative(phi, a, b, c - 1)
    return result


def main():
    assert __debug__
    basis = W["space"](5, WEIGHT, 0)
    assert len(basis) == 20
    cycle = {
        0: -6,
        2: 13,
        3: 13,
        5: 4,
        8: -1,
        9: 5,
        10: -5,
        11: -1,
        12: 1,
        15: 5,
        16: -1,
        18: 1,
    }
    cochain = {i: first_action(fields) for i, fields in enumerate(basis)}
    columns = W["transpose"](W["mat"](4, WEIGHT, 0), len(W["space"](4, WEIGHT, 0)))
    assert all(W["dot"](column, cycle) == 0 for column in columns)
    assert all(W["dot"](row, cochain) == 0 for row in W["mat"](5, WEIGHT, 0))
    pairing = W["dot"](cochain, cycle)
    assert pairing == 1440
    print("First wave at p=13 q=14, weight", WEIGHT)
    print("Cochain", *(cochain[i] for i in range(len(basis))))
    print("Cycle", *(cycle.get(i, 0) for i in range(len(basis))))
    print("Pairing", pairing)


if __name__ == "__main__":
    main()

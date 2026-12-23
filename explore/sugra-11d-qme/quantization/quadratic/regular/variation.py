"""Polarized J3 Euler derivatives on the regular rotation background."""

import sys
from itertools import product
from pathlib import Path

from sympy import Integer, expand, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "curvature-coupling"))
from completion import three_potentials
from flat_vertex import dot, scaled, total


def letters(prefix):
    return symbols(prefix + "0:5")


def axis(i):
    return tuple(Integer(i == j) for j in range(5))


def transverse(p, q):
    return dot(p[:3], q[:3])


p, q, u, v, w = map(letters, "pquvw")
dy, dz = axis(3), axis(4)
h, b, d = symbols("h b d")
second = [(axis(i), 1) for i in range(3)] + [(total(dy, scaled(b, dz)), h)]
third = total(dy, scaled(d, dz))
minus_z = scaled(-1, dz)


def background(*directions):
    return tuple((r, minus_z) for r in directions)


def scalar_test():
    # A symmetric Hessian and a pure third derivative are independent.
    # Odd part in t picks the one third derivative out of the three R slots.
    value = 0
    for (r, a), (s, c) in product(second, repeat=2):
        if r == s:
            continue
        for sign in (1, -1):
            t = scaled(sign, third)
            m = scaled(-1, total(p, r, s, t))
            value += sign * a * c * three_potentials(
                ((m, w), (p, u)), background(r, s, t)
            )
    expected = transverse(p, p) * (w[4] * u[3] - w[3] * u[4])
    # Three choices of the cubic jet, divided by 3!, then odd projection.
    assert expand(value - 4 * expected) == 0
    print("potential", expand(expected))


def vector_test(j):
    # Average signs in the two background slots for two second derivatives.
    # For a second and a third derivative use the odd part in the last slot.
    result = 0
    cubic = 0
    for r, a in second:
        for s, c in second:
            if r == s:
                continue
            for sign in (1, -1):
                g = scaled(sign, r)
                k = scaled(sign, s)
                m = scaled(-1, total(p, q, g, k))
                result += a * c * three_potentials(
                    ((p, u), (q, v)), background(g, k) + ((m, axis(j)),)
                )
        for sign in (1, -1):
            t = scaled(sign, third)
            m = scaled(-1, total(p, q, r, t))
            cubic += sign * a * three_potentials(
                ((p, u), (q, v)), background(r, t) + ((m, axis(j)),)
            )
    assert expand(cubic) == 0
    b0 = h * (transverse(p, p) * transverse(q, q) - transverse(p, q) ** 2)
    b0 += (transverse(p, p) * q[3] ** 2 + transverse(q, q) * p[3] ** 2
           - 2 * p[3] * q[3] * transverse(p, q))
    # Keep the divergence terms here to check the unrestricted symbol as well.
    expected = b0 * (dot(total(p, q), v) * u[j] - dot(total(p, q), u) * v[j])
    # Unvaried potential slots have symmetry factor 1/2!, sign average 1/2.
    assert expand(result - 4 * expected) == 0
    print("vector", "yz"[j - 3], "cubic 0, quadratic terms", len(expand(expected).args))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    scalar_test()
    vector_test(3)
    vector_test(4)

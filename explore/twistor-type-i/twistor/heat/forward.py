"""Independent scalar polarizations and affine-chart checks of forward tree values."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import factorial as fac, prod
import json
import sympy as sp


def rising(a, n):
    return prod(a + i for i in range(n))


def beta(a, b):
    # Direct integration by parts of u^(a-1)(1-u)^(b-1) on [0,1].
    return prod(Q(i, i + b) for i in range(1, a)) / b if a > 1 else Q(1, b)


def affine(exponents):
    # Integrate three radii separately in the affine chart with Z_0=1.
    total = sum(exponents) + 4
    value = Q(1)
    for k in reversed(exponents[1:]):
        total -= k + 1
        value *= beta(k + 1, total)
    assert total == exponents[0] + 1
    assert value == Q(prod(map(fac, exponents)), fac(sum(exponents) + 3))
    return value


def jets():
    z, x, y, Z, X, Y = sp.symbols("z x y zb xb yb")
    b, r, s = sp.symbols("b r s", positive=True, integer=True)
    norm = 1 + z * Z + x * X + y * Y
    U = z**r * (Y / norm) ** b
    R = z**2 * (Y / norm) ** 4
    c = b + 4 * s
    T = R**s * U
    for i in (Z, X, Y):
        assert sp.cancel(b * sp.diff(T, i) - c * R**s * sp.diff(U, i)) == 0
    # Ordered dx wedge d(T dz) with the common T removed.
    M = sp.Matrix.hstack(
        sp.eye(3)[:, 1], sp.Matrix([sp.cancel(sp.diff(T, i) / T) for i in (z, x, y)]), sp.eye(3)[:, 0]
    )
    assert sp.cancel(M.det() + c * Y / norm) == 0


def polarized(n, half):
    # Solve the coefficient equations f^2=G and (1-z)G=1.
    a = [Q(1)]
    for k in range(1, n + 1):
        a.append(
            (1 - sum(a[i] * a[k - i] for i in range(1, k))) / Q(2) if half else a[-1]
        )
    assert a[n] * fac(n) == rising(Q(1, 2) if half else 1, n)
    return a[n] * fac(n)


def amplitudes(m, s, t):
    row = {"indices": [m, s, t]}
    for closed in (False, True):
        b = 2 * m + (6 if closed else 4)
        c = b + 4 * s
        rate = 2 * c * (c + 1 + closed)
        # Homogeneous powers of the components and their conjugates in the norm.
        if closed:
            hol = [5, 2 * b - 8, 0, 0]
            anti = [0, 0, 0, 2 * b + 1]
            color = Q(-2)
            wedge = Q(c * c, 16)
        else:
            hol = [2, 3 * m + 2, 0, 0]
            anti = [0, 0, 0, 3 * m + 6]
            color = Q(2)
            wedge = Q(1)
        hol[0] += 2 * s
        hol[1] += 2 * s
        anti[3] += 4 * s
        assert sum(anti) - sum(hol) == (4 if closed else 2)
        powers = [a + h + 2 * t * (i < 2) for i, (a, h) in enumerate(zip(anti, hol))]
        integral = affine(powers)
        coupling = polarized(s, not closed) * polarized(t, not closed)
        answer = color * wedge * Q(b, c) * coupling * integral
        assert answer and (answer < 0) == closed
        row["closed" if closed else "open"] = [
            rate,
            s + t + (1 if closed else -1),
            str(answer),
        ]
    return row


def verify():
    jets()
    tests = [amplitudes(*a) for a in product(range(9), repeat=3)]
    assert tests[0]["closed"] == [96, 1, "-1/192203088000"]
    assert tests[0]["open"] == [40, -1, "1/1081080"]
    # Check topology by the number of connected components after cutting closed lines.
    counts = [0, 0, 0]
    for spheres, boundary, open_cycles, closed_cycles in product(range(13), repeat=4):
        if not spheres + boundary:
            continue
        for blocks in range(1 if boundary else 0, boundary + 1):
            if boundary == 0 and open_cycles:
                continue
            closed = spheres + blocks - 1 + closed_cycles
            opened = boundary - blocks + open_cycles
            degree = opened + 2 * closed - boundary - 2 * spheres
            assert degree == blocks - 2 + open_cycles + 2 * closed_cycles
            assert (degree == -2) == (boundary == 0 and closed_cycles == 0)
            assert (degree == -1) == (blocks == 1 and not (open_cycles + closed_cycles))
            counts[min(degree + 2, 2)] += 1
    return {
        "counts": counts,
        "pairs": len(tests),
        "controls": [tests[i] for i in (0, 1, 9, 90, 91, 728)],
        "sha256": sha256(json.dumps(tests, separators=(",", ":")).encode()).hexdigest(),
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

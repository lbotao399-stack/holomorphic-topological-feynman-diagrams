"""Shape dependence of the first Moyal variation at four loops."""

import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import marked_four as m
from real_channels import (
    B3,
    B4,
    F,
    P,
    bases,
    columns,
    high,
    jac,
    low,
    ordered,
    pi2,
    sign,
    u,
    unmarked,
    v,
    w,
)


def bounded_sign(c):
    """Horner intervals for polynomials in pi squared."""
    a = b = 0
    for term in sp.Poly(c, pi2).all_coeffs():
        values = [term + y * t for y in (a, b) for t in (low, high)]
        a, b = min(values), max(values)
    assert a * b > 0
    return 1 if a > 0 else -1


def compare(a, b, low9):
    assert sign(a) == sign(b) == -1
    assert sign(10**9 * a - low9 * b) == -1
    assert sign(10**9 * a - (low9 + 1) * b) == 1
    print("ratio times 10^9", low9, low9 + 1)


def shape(K6, K7):
    assert ordered(K7) == ["-" * j for j in range(1, 7)]
    for x, y in [(u, v), (u, w), (v, w)]:
        numerator = (K7.diff(x) - K7.diff(y)) * K6 - K7 * (K6.diff(x) - K6.diff(y))
        poly = sp.cancel(numerator / (x - y))
        terms = sp.Poly(poly.subs({u: u + v + w, v: v + w}, simultaneous=True), u, v, w)
        assert terms.is_homogeneous and terms.total_degree() == 7
        assert len(terms.terms()) == 36
        assert all(bounded_sign(c) == 1 for c in terms.coeffs())
        print("transfer", x, y, "positive", len(terms.terms()))
    for q, lo in [((1, 1, 1), 58435304), ((1, 0, 0), 241814767)]:
        point = dict(zip((u, v, w), q, strict=True))
        compare(K7.subs(point), (P * K6).subs(point), lo)


def stripe(expr, degree, expected, endpoints=(488, 499)):
    """Clear (1+L)^degree(1+D)^degree in the sloping strip."""
    left, right = endpoints
    # First replace u by (526 w + L)/100. Now take both positive charts.
    shifted = sp.Poly(expr.subs({v: 1, u: (526 * w + u) / 100}), u, w)
    assert shifted.total_degree() == degree
    values = {}
    for (i, j), c in shifted.terms():
        for a in range(degree + 1):
            z = sum(
                sp.binomial(i, k)
                * left ** (i - k)
                * right**k
                * sp.binomial(degree - i, a - k)
                for k in range(max(0, a - degree + i), min(i, a) + 1)
            )
            for b in range(j, degree + 1):
                if left == right and a > 0:
                    break
                values[a, b] = (
                    values.get((a, b), 0) + z * sp.binomial(degree - j, b - j) * c
                )
    assert len(values) == (degree + 1) * (1 if left == right else degree + 1)
    assert all(bounded_sign(c) == expected for c in values.values())
    print(
        "strip", left, right, "degree", degree, "terms", len(values), "sign", expected
    )


def velocity(B, D, full):
    # Velocity at B=0 is -D/A. Its derivative along the zero is E/(A^2 B_u).
    A = P * B.diff(u)
    E = sp.expand(
        D * (A.diff(w) * B.diff(u) - A.diff(u) * B.diff(w))
        - A * (D.diff(w) * B.diff(u) - D.diff(u) * B.diff(w))
    )
    stripe(E, 11, -1 if full else 1)
    for rho, lo in enumerate((74525, 142482) if full else (-60358, -105748)):
        # Isolate the root and check two signs on the full isolating interval.
        a, b = F(4), F(11)
        tree = B.subs({v: 1, w: rho})
        for _ in range(55):
            mid = (a + b) / 2
            if sign(tree.subs(u, mid)) > 0:
                a = mid
            else:
                b = mid
        assert sign(tree.subs(u, a)) == 1 and sign(tree.subs(u, b)) == -1
        for j in (0, 1):
            val = (D + F(lo + j, 10**6) * A).subs({v: 1, w: rho})
            change = sp.Poly(
                sp.cancel((1 + u) ** 5 * val.subs(u, (a + b * u) / (1 + u))), u
            )
            assert len(change.terms()) == 6
            assert all(sign(c) == 1 - 2 * j for c in change.coeffs())
        print(
            "full" if full else "omitted", "w/v", rho, "velocity times 10^6", lo, lo + 1
        )


def main():
    K6, B, _, _, two7 = unmarked()
    q, j, j3 = columns(7)
    u6 = m.pair(m.get("soft_distinct", "u6 "))
    u7 = m.pair(m.get("marked_four", "u7 "), 1)
    soft = m.pair(m.get("marked_four", "soft K7 "), 2)
    K7 = sp.expand(q - u7 * j - u6 * j3)
    D = sp.expand(u7 * j + u6 * j3 + B3 * B4 * jac(7, 9))
    assert sp.expand(K7 + two7 + D) == 0
    assert (
        sp.expand(
            K7
            - sum(
                m.pair(m.get("marked_four", f"K7 {i} "), 2) * z
                for i, z in enumerate(bases[7])
            )
        )
        == 0
    )
    shape(K6, K7)
    stripe(B, 4, 1, (488, 488))
    stripe(B, 4, -1, (499, 499))
    velocity(B, D, True)
    velocity(B, sp.expand(D + soft * j / 210), False)


if __name__ == "__main__":
    assert __debug__
    main()

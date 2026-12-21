"""Two K3 charge insertions, the torus orbit and the enhancement singularities."""

import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import sympy as sy

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compact import E2, E4, E6, LAST, ZERO, D, add, evaluate, probe, scale, series

CONSTANT = (0, 1) + (0,) * (LAST - 1)
AXIS = (1, -1, 0, 0, 0, 0, 0, 0)


def insertions():
    # Q=AXIS/2. The two factors 2 from -i Z_new and the Hessian cancel /4.
    rows = [probe(*args, (0, 0, 0)) for args in [(AXIS, ZERO), (ZERO, AXIS)]]
    eisen = series(E4, E6, D)
    j = series(E4, E4, E4, D)
    lhs = add(series(E2, eisen), scale(5, j), scale(-3456, CONSTANT))
    assert lhs == tuple(-6 * (n - 1) * v for n, v in enumerate(eisen))
    # Entries are the constant part and coefficient of 1/(pi*tau_2).
    seed = (scale(F(1, 6), lhs), scale(-F(1, 2), eisen))
    assert (seed[0][:2], seed[1][:2]) == ((1, 0), (F(-1, 2), 120))
    haupt = add(j, scale(-744, CONSTANT))
    assert haupt[:4] == (1, 0, 196884, 21493760)
    grav = (scale(-2, series(E2, eisen)), scale(6, eisen))
    assert grav[0] == add(scale(-12, seed[0]), scale(10, haupt), scale(528, CONSTANT))
    assert grav[1] == scale(-12, seed[1])
    assert grav[0][1] == 46 + 2 * (244 - 3) == 528
    count = 0
    for k1 in (0, *range(4, 21), 24):
        k2 = 24 - k1
        values = []
        for k, row in zip((k1, k2), rows, strict=True):
            scalar, hessian, _ = evaluate(row, k1, k2)
            assert scalar == scale(-1, eisen)
            beta = 6 * k - 60
            # For Q of length squared 1/2, tr_56 Q^2=6, tr_133 Q^2=18.
            charged = 2 * (F(k - 4, 2) * 6 - 18) if k else -2 * 30
            assert hessian[0] == 0 and hessian[1] == beta == charged
            gauge = (hessian, scale(-F(1, 4), scalar))
            assert gauge[0] == add(
                scale(F(1, 2), haupt), scale(-F(1, 2), seed[0]), scale(beta, CONSTANT)
            )
            assert gauge[1] == scale(-F(1, 2), seed[1])
            assert scale(24, gauge[1]) == grav[1]
            assert add(scale(24, hessian), scale(-1, grav[0])) == add(
                scale(2, haupt), scale(144 * k - 1968, CONSTANT)
            )
            values.append(hessian)
            count += 1
        assert add(values[0], scale(-1, values[1])) == scale(6 * (k1 - k2), CONSTANT)
    print("smooth pairs", count // 2, "gauge series", count, "levels -1..", LAST - 1)
    print("G_0 holomorphic part", *map(str, evaluate(rows[0], 0, 24)[1][:5]))
    print("G_grav holomorphic part", *map(str, grav[0][:5]))
    print("seed holomorphic part", *map(str, seed[0][:5]))
    print("seed inverse pi*tau2 part", *map(str, seed[1][:5]))


def orbit():
    x, y, t = sy.symbols("x y t", positive=True)
    f = sy.exp(t) * (1 - 1 / t) + sy.exp(-t) * (1 + 1 / t)
    assert sy.simplify(t**2 * (f.diff(t, 2) - f) - 2 * f) == 0
    assert sy.simplify(f / t - 2 * (sy.sinh(t) / t).diff(t).rewrite(sy.exp)) == 0
    assert sy.limit(f / t**2, t, 0) == sy.Rational(2, 3)
    g = x * sy.log((x + 1) / (x - 1)) - 2
    assert sy.simplify((x**2 - 1) * g.diff(x, 2) + 2 * x * g.diff(x) - 2 * g) == 0
    # Hyperbolic distance cosh((T,U)) with U=i and T=x+i*y.
    r = (x**2 + y**2 + 1) / (2 * y)
    assert sy.simplify(y**2 * (r.diff(x) ** 2 + r.diff(y) ** 2) - r**2 + 1) == 0
    assert sy.simplify(y**2 * (r.diff(x, 2) + r.diff(y, 2)) - 2 * r) == 0
    print("unfolding seed and radial eigenvalue 2 PASS")
    # For s=M^2, the log coefficients of the two cusp moments are -1, s
    # when the second integrand carries 1/(pi*tau2).
    s = sy.Symbol("s")
    log_gauge = -sy.Rational(1, 2) + (1 + s / 2) / 2
    log_grav = -10 + 12 * (1 + s / 2)
    assert log_gauge == s / 4 and log_grav == 2 + 6 * s
    assert 24 * log_gauge - log_grav == -2
    print("log(M^2) coefficients per root", log_gauge, log_grav, -2)
    # On T=U the equation is n2*U^2+(n1-m1)*U+m2=0.
    # For U=2i, i, rho its minimal polynomial is X^2+bX+c.
    for name, b, c, expected in (("2i", 0, 4, 2), ("i", 0, 1, 4), ("rho", 1, 1, 6)):
        roots = []
        # (2*m1+b*n2)^2 + (4*c-b^2)*n2^2=4.
        for n2, m1 in product(range(-1, 2), repeat=2):
            m2, n1 = c * n2, m1 + b * n2
            if m1 * n1 + m2 * n2 == 1:
                roots.append((m1, m2, n1, n2))
        assert len(roots) == expected
        print(name, "roots", *roots, "log|T-U|", -4 * expected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    insertions()
    orbit()

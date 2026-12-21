"""Constant Einstein-frame variations in the fixed-flux sector."""

import sys
from itertools import product
from pathlib import Path

import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parent))
from k3 import f1, f2, f3, quartic
from k3 import m1 as m


def check():
    r, t, v, w = s.symbols("r t V_1 V_2", positive=True)
    b = 1 / ((2 * s.pi) ** 4 * 9 * 2**13)
    flux = (m, f1, f2, f3)
    norm = 2 * m**2 + 4 * (f1**2 + f2**2 + f3**2)
    det = s.prod(
        -2 * m + 4 * (i * f1 + j * f2 + i * j * f3)
        for i, j in product((-1, 1), repeat=2)
    )
    tracefree = lambda a: s.rem(s.expand(a), norm, m)
    assert tracefree(quartic(m, m) - 3 * det / 2) == 0
    octic = s.Rational(9, 64) * (2 * m) ** 4 * det
    # Uniform internal rescaling. External length scales as r^-8.
    coeff = dict(zip(flux, (q / r**4 for q in flux)))
    pure = 48 * b * (768 * s.pi**2) ** 2
    assert pure == 24
    assert r ** (-24) * r**8 * r**16 == 1
    for chi, membranes in [(24, 24), (0, 0)]:
        second = 32 * s.pi**2 * chi
        assert 48 * b * 768 * s.pi**2 * second - membranes == 0
        square = 768 * s.pi**2 * w + second * v
        mixed = b * r ** (-24) * r**4 * square * quartic(m, m).xreplace(coeff)
        eighth = b * r ** (-24) * r**8 * v * w * octic.xreplace(coeff)
        B = (w + chi * v / 24) * det / (1024 * s.pi**2)
        C = v * w * m**4 * det / (524288 * s.pi**4)
        assert tracefree(mixed - B / r**36) == 0
        assert s.cancel(eighth - C / r**48) == 0
        assert tracefree((mixed + eighth).diff(r).subs(r, 1) + 36 * B + 48 * C) == 0
        # Tune the first derivative, keeping the independent quartic factor.
        residual = s.cancel((36 * B + 48 * C) / det)
        tuned = s.solve(residual, m**4)[0]
        assert s.cancel(tuned + 384 * s.pi**2 * (1 / v + s.Rational(chi, 24) / w)) == 0
        assert s.cancel(((B + C) / B).subs(m**4, tuned)) == s.Rational(1, 4)
        print("second Euler number", chi, "net tension", 0, "tuning m^4", tuned)
    assert s.det(s.Matrix([[1, 1], [-36, -48]])) == -12
    print("flat value and derivative determinant", -12)
    # Independent scales, no volume flux. The orthonormal components
    # of a mixed flux scale as 1/(r^2 t^2), the class stays fixed.
    witness = {m: 0, f2: s.I * f1, f3: 0}
    assert norm.xreplace(witness) == 0
    assert det.xreplace(witness).expand() == 1024 * f1**4
    for chi in [24, 0]:
        source = (
            b
            * (r * t) ** (-12)
            * (768 * s.pi**2 * w * t**4 + chi * 32 * s.pi**2 * v * r**4)
            * quartic(0, 0).xreplace(witness).subs(f1, f1 / (r * t) ** 2)
        )
        derivatives = [
            s.cancel(s.diff(source, x).subs({r: 1, t: 1}) * s.pi**2 / f1**4)
            for x in (r, t)
        ]
        assert derivatives == [
            -20 * w - s.Rational(16 * chi, 24) * v,
            -16 * w - s.Rational(20 * chi, 24) * v,
        ]
        print("witness curvature forces in units f1^4/pi^2", derivatives)
    print("all scale and charge tests passed")


if __name__ == "__main__":
    check()

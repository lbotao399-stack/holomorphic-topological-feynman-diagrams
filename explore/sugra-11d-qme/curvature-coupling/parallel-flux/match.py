"""Compare the 11D Kaluza-Klein equations to the five-dimensional reduction."""

import sys
from pathlib import Path

import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mixed import matrices, triples
from one_sphere import invariant, lam, masses, t, x


def main():
    general, dipole = map(invariant, masses())
    tests = [0, 0]
    for degree in range(1, 17):
        wave = degree * (degree + 1)
        if degree == 1:
            target = x**5 * (x - 8) * dipole
            points = 7
        else:
            target = (
                x**4 * (x - wave - 6) * (x - wave + 2) ** 2 * general.subs(lam, wave)
            )
            points = 9
        for p, m, n in triples[:points]:
            a, b = s.Rational(m, p), s.Rational(n, p)
            assert a**2 + b**2 == 1
            ff = (a, b, 1, -1, b, a)
            data = matrices((degree, 0, 0, 0), ff)
            assert data.HH.rows + data.BB.rows == points - 1
            assert data.E.rows == (12 if degree == 1 else 14)
            assert (
                data.E.charpoly(x).as_expr() - target.subs(t, (a * b) ** 2)
            ).expand() == 0
            tests[int(degree > 1)] += 1
        assert len({s.Rational(m, p) ** 2 for p, m, n in triples[:points]}) == points
    print("dipole characteristic identities", tests[0])
    print("higher degree characteristic identities", tests[1])
    print("relative factors x^5(x-8) and x^4(x-lambda-6)(x-lambda+2)^2")


if __name__ == "__main__":
    main()

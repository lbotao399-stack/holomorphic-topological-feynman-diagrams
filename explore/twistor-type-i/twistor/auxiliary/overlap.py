"""Check the entire off-shell mixed box on the projective overlap."""

import json
from itertools import product
from math import comb

from sympy import Matrix, zeros, eye, symbols, expand, Poly


def simplify(m):
    return m.applyfunc(expand)


def overlap():
    z, x, y = q = Matrix(symbols("z x y"))
    other = Matrix([-1 / z, x / z, y / z])
    jac = other.jacobian(q)
    back = jac.inv()
    assert jac.det() == 1 / z**4
    alpha = Matrix([1 / z, 0, 0])
    # A generic second jet. These thirty monomials span at every fibre point.
    exponents = [v for v in product(range(3), repeat=3) if sum(v) <= 2]
    monomials = Matrix([z**a * x**b * y**c for a, b, c in exponents])
    matrices, waves = [], []
    t_wave = symbols("s")
    for label in "vw":
        original = Matrix(3, 10, symbols(f"{label}:30")) * monomials
        i = int(label == "w")
        # Truncated exponential of the free wave at the chosen overlap point.
        shift = q[i] - int(i == 0)
        wave = expand(1 + t_wave * shift + t_wave**2 * shift**2 / 2)
        coeffs = Poly(wave, z, x, y)
        waves.extend(
            (variable, coeffs.coeff_monomial(power) if j == i else 0)
            for variable, (j, power) in zip(
                symbols(f"{label}:30"), product(range(3), exponents), strict=True
            )
        )
        m = original.jacobian(q)
        transformed = simplify((jac * original).jacobian(q) * back)
        normal = alpha.dot(original)
        covector = Matrix([normal.diff(t) for t in q])
        assert simplify(
            back * transformed * jac - m + original * alpha.T + normal * eye(3)
        ) == zeros(3)
        assert expand(transformed.trace() - m.trace() + 4 * normal) == 0
        assert expand(jac[0, :].dot(original) / other[0] + normal) == 0
        # Coefficient of the covector in the pullback on each chart.
        old = [m.diff(t) for t in q]
        new = [simplify(back * transformed.diff(t) * jac) for t in q]
        for i, j in enumerate(new):
            assert simplify(
                j - old[i] + covector[i] * eye(3) + eye(3)[:, i] * covector.T
            ) == zeros(3)
        central = Matrix([a.trace() for a in old]) - 2 * covector
        assert simplify(
            central
            - Matrix(
                [(z**2 * (original / z**2).jacobian(q).trace()).diff(t) for t in q]
            )
        ) == zeros(3, 1)
        matrices.append((old, new, covector, central))

    (left, L, u, du), (right, R, v, dv) = matrices

    # Removing both common factors N/4 and B gives the coefficients of dA.
    def trace_form(a, b):
        return Matrix(
            [
                expand((a[i] * b[j] - a[j] * b[i]).trace())
                for i, j in ((1, 2), (2, 0), (0, 1))
            ]
        )

    defect = simplify(trace_form(left, right) - trace_form(L, R))
    expected = simplify(u.cross(dv) + du.cross(v))
    assert defect == expected
    counts = [len(t.as_ordered_terms()) for t in defect]
    # Integrated test in a free momentum frame, with B undifferentiated.
    k, l, p = eye(3).columnspace()
    rows = []
    for i, j in product(range(3), repeat=2):
        a, b = eye(3)[:, i], eye(3)[:, j]
        term = (
            k.dot(a) * k.cross(l) * k.dot(b) + k.dot(a) * k.cross(l) * l.dot(b)
        ).dot(p)
        rows.append(int(term))
    assert rows == [1, 1, 0, 0, 0, 0, 0, 0, 0]
    observed = expand(
        (defect.dot(p) * t_wave).xreplace(dict(waves)).subs({z: 1, x: 0, y: 0})
    )
    assert observed == t_wave**4 - t_wave**3
    return dict(
        wave=str(observed),
        jets=3 * comb(5, 3),
        jacobian=str(jac.det()),
        box_coefficients=3 * 30**2,
        nonzero_terms=counts,
        principal_rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(overlap(), indent=2))

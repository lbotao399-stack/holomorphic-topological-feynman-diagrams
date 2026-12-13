"""Twistor mixed anomaly with moving couplings, including all jets of the normal."""

from sympy import Matrix, symbols, Poly, expand, Rational, factorial, linsolve
from itertools import product
from math import prod
from pathlib import Path
import json
from argparse import ArgumentParser

k, l, p = Matrix.eye(3).columnspace()
a, b, c = symbols("a b c")
e = Matrix([a, b, c])
h, j, m, n = symbols("h j m n")
A, C, D = symbols("A C D")


def det(x, y, z):
    return x.cross(y).dot(z)


def shift(P, **weights):
    # Every power uses the falling factorial of its own vertex coefficient.
    variables = [{"h": h, "j": j, "m": m, "n": n}[t] for t in weights]
    return expand(
        sum(
            val * prod(factorial(w) / factorial(w - r) for w, r in zip(weights.values(), powers))
            for powers, val in Poly(P, *variables).terms()
            if all(w >= r for w, r in zip(weights.values(), powers))
        )
    )


def sphere(u, v, w, K, L, R):
    direct = (u.dot(L), v.dot(R), w.dot(K))
    reverse = (u.dot(R), v.dot(K), w.dot(L))
    xyz = (u.dot(e), v.dot(e), w.dot(e))
    return [
        (
            sum(
                prod((xyz[i] if t else direct[i]) for i, t in enumerate(mask))
                - prod((xyz[i] if t else reverse[i]) for i, t in enumerate(mask))
                for mask in product((0, 1), repeat=3)
                if sum(mask) == d
            )
            / 2
        )
        for d in range(3)
    ]


def mixed(u, v):
    K, L, P = k + h * e, l + j * e, p + m * e
    box = shift(-det(K, L, P) * u.dot(L) * v.dot(K) / 2, h=2, j=2, m=1, n=1)
    q = -K - L - p
    Y = k + l + h * e
    w = (q - p).cross(Y)
    sph = sphere(u, v, w, k, l, -Y)
    corrected = [shift(-t / 4, h=4 - d, j=2) for d, t in enumerate(sph)]
    # disk at tail of open propagator
    opened = 0
    for x, y, s in ((p, q, -1), (q, p, 1)):
        opened += (
            s
            * (
                det(e, k, x) * u.dot(e) * v.dot(-L - 2 * y)
                + det(e, l, y) * v.dot(e) * u.dot(-K - 2 * x)
            )
            / 2
        )
    disk = shift(opened + det(u, v, e.cross(Y)) * det(e, Y, p), h=2, j=2)
    return [box, *corrected, disk]


def pointwise():
    """Verify the coordinate change and every coefficient of the corrected sphere."""
    z, x, y = symbols("z x y")
    coords = Matrix([z, x, y])
    transform = Matrix([-1 / z, x / z, y / z])
    jac = transform.jacobian(coords)
    assert jac.det() == z**-4
    unit = k
    basis = (k, l, p)
    for i, t in enumerate(coords):
        left = jac.inv() * jac.diff(t)
        right = -(basis[i] * unit.T + unit[i] * Matrix.eye(3)) / z
        assert (left - right).applyfunc(expand) == Matrix.zeros(3)
    # Rank-one vector gradients suffice by multilinearity. Separate arbitrary
    # momenta from the values, one value and its gradient per vector slot.
    U, V, W = (Matrix(symbols(f"{s}:3")) for s in ("u", "v", "w"))
    jets = (U * k.T, V * l.T, W * p.T)
    normal = (U * e.T, V * e.T, W * e.T)

    def comm(mats):
        X, Y, Z = mats
        return (X * (Z * Y - Y * Z)).trace() / 2

    def coefficients(base):
        return [
            expand(
                sum(
                    comm([normal[i] if t else base[i] for i, t in enumerate(mask)])
                    for mask in product((0, 1), repeat=3)
                    if sum(mask) == d
                )
            )
            for d in range(4)
        ]

    raw = coefficients(jets)
    assert raw[3] == 0
    assert all(expand(left - right) == 0 for left, right in zip(sphere(U, V, W, k, l, p), raw))
    # The basis k,l,p is free, e arbitrary. Strip the powers z^(4-d)
    # using homogeneity. The Euler shift contributes one identity matrix.
    changed = coefficients([M + 3 * E - Matrix.eye(3) * E.trace() for M, E in zip(jets, normal)])
    target = [raw[0] + 3 * raw[1] + 9 * raw[2], raw[1] + 6 * raw[2], raw[2], 0]
    assert all(expand(x - y) == 0 for x, y in zip(changed, target))
    old = raw[0] + 3 * raw[1] / 2 + 5 * raw[2] / 2
    new = changed[0] - 3 * changed[1] / 2 + 5 * changed[2] / 2
    assert expand(old - new) == 0
    return dict(
        inversion_jacobian=str(jac.det()),
        sphere_action_on_basis=[[1, 3, 9], [0, -1, -6], [0, 0, 1]],
        invariant_sphere_coefficients=["1", "3/2", "5/2"],
        unshifted_monomials=[len(Poly(x, a, b, c, *U, *V, *W).terms()) for x in raw[:3]],
    )


def run():
    equations = []
    rows = []
    for u, v in product((l, p), (k, p)):
        cols = mixed(u, v)
        total = sum(q * t for q, t in zip(cols, [1, 1, C, D, A]))
        equations += Poly(expand(total), a, b, c).coeffs()
        assert expand(total.subs({A: Rational(1, 2), C: 0, D: -2})) == 0
        assert expand(total.subs({A: Rational(1, 2), C: Rational(3, 2), D: Rational(5, 2)})) == 0
        rows.append(
            dict(
                u=[int(i) for i in u],
                v=[int(i) for i in v],
                coefficients=[str(q) for q in cols],
                uncorrected=str(expand(cols[0] + cols[1])),
            )
        )
    sol = linsolve(equations, (C, D, A))
    assert sol == {(D / 3 + Rational(2, 3), D, Rational(1, 2))}
    assert len([row for row in rows if row["uncorrected"] != "0"]) == 4
    return dict(
        frame="k,l,p with dz=a*k+b*l+c*p, normalized z=1",
        units="N/2",
        columns=["box", "sphere_0", "sphere_1", "sphere_2", "disk_correction"],
        rows=rows,
        conditions=len(equations),
        solution_C_D_A=str(sol),
        pointwise=pointwise(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    path = Path(__file__).with_suffix(".json")
    content = json.dumps(data, indent=2) + "\n"
    if parser.parse_args().write:
        path.write_text(content)
    elif path.read_text() != content:
        raise ArithmeticError("Twistor receipt changed")
    print(
        len(data["rows"]),
        "polarization choices,",
        data["conditions"],
        "coefficient equations",
        data["solution_C_D_A"],
        "pointwise gluing passed",
    )

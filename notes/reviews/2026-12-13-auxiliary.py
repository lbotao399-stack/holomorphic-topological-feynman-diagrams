"""Direct mixed box and projective inversion, in the unregularized fields."""

import json
from itertools import permutations
from sympy import Matrix, Rational, symbols, eye, exp, diff, Poly, expand


def box():
    # Start with the first vector, retaining both cyclic orientations.
    basis = [eye(3)[:, i] for i in range(3)]
    zero = Matrix.zeros(3, 1)
    incoming = basis + [-sum(basis, zero)]
    count = Matrix.zeros(3)
    for tail in permutations(range(1, 4)):
        order = (0,) + tail
        levels = [zero]
        for i in order:
            levels.append(levels[-1] + incoming[i])
        assert levels[-1] == zero
        rows = []
        for i in (0, 1):
            midpoint = 2 * levels[order.index(i)] + incoming[i]
            rows.append(Matrix.hstack(*(2 * p - midpoint for p in levels[1:])))
        count += rows[0] * (eye(4) + Matrix.ones(4)) * rows[1].T
    # Factor 20 for simplex, 12 for graph and determinant, H² C_A = 3/2.
    coeff = count * Rational(3, 2 * 20 * 12)
    assert coeff == -basis[1] * basis[0].T / 4
    return [[str(c) for c in row] for row in coeff.tolist()]


def jets():
    z, x, y = symbols("z x y")
    s = symbols("s")
    k, l, p = [Matrix(symbols(t + "0:3")) for t in ("k", "l", "p")]
    V, W = [Matrix(symbols(t + "0:3")) for t in ("V", "W")]
    X = Matrix([z, x, y])
    phi = Matrix([-1 / z, x / z, y / z])
    inv = Matrix([-1 / z, -x / z, -y / z])
    J = phi.jacobian(X)
    assert J.det() == 1 / z**4
    assert phi.subs(dict(zip(X, inv)), simultaneous=True).applyfunc(expand) == X
    # At a general source point strip the exponential and apply the
    # ordinary product rule to the full transformed Jacobian in the pullback.
    jv = J * V
    D = (jv.jacobian(X) + jv * k.T) * J.inv()
    f = V[0] / z
    df = Matrix([diff(f, b) + k[i] * f for i, b in enumerate(X)])
    for i, b in enumerate(X):
        direct = J.inv() * (D.diff(b) + k[i] * D) * J
        expected = k[i] * V * k.T - df[i] * eye(3) - eye(3)[:, i] * df.T
        assert (direct - expected).applyfunc(expand) == Matrix.zeros(3)
    src = Matrix([1, 0, 0])
    dst = Matrix([-1, 0, 0])
    origin = dict(zip(X, dst))
    Jinv = J.subs(dict(zip(X, inv)), simultaneous=True)
    assert Jinv.subs(origin) == eye(3)
    phase = inv - src

    def wave(P):
        return exp(s * P.dot(phase))

    def tables(P, A):
        vector = Jinv * A * wave(P)
        Jvec = vector.jacobian(X)
        return [Jvec.diff(z0).subs(origin) for z0 in X]

    U = tables(k, V)
    Z = tables(l, W)
    gau = [diff(wave(p), z0).subs(origin) for z0 in X]
    assert Matrix(gau) == s * p
    det = Matrix.hstack(k, l, p).det()
    local = -det * k.dot(W) * l.dot(V) * s**5
    moved = 0
    for i, j, h in permutations(range(3)):
        moved -= (-1) ** (j != (i + 1) % 3) * (U[i] * Z[j]).trace() * gau[h]
    poly = Poly(moved - local, s)
    defect = det * (V[0] * l.dot(W) + k.dot(V) * W[0])
    assert poly.degree() == 4
    assert expand(poly.nth(4) - defect) == 0

    def pair(A, P):
        df = A[0] * (s * P - src)
        return df, s**2 * P.dot(A) * P - 2 * df

    U0, U1 = pair(V, k)
    Z0, Z1 = pair(W, l)
    full = s * p.dot(U0.cross(Z1) + U1.cross(Z0))
    assert expand(moved - local - full) == 0
    args = [k, l, p, V, W]
    point = {}
    for i, v in zip([0, 1, 2, 0, 1], args):
        point.update(zip(v, eye(3)[:, i]))
    assert poly.nth(4).subs(point) == 1
    return dict(
        general_point_entries=27,
        normalization="N/4",
        monomial_counts={
            str(j): len(Poly(poly.nth(j), *sum((list(A) for A in args), [])).terms())
            for j in range(5)
            if poly.nth(j) != 0
        },
        axis=[int(poly.nth(j).subs(point)) for j in range(6)],
    )


if __name__ == "__main__":
    print(json.dumps(dict(box_per_N=box(), defect=jets()), indent=2))

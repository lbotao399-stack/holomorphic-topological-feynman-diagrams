"""Check the outer contraction at the unreduced 418 through 421 current solutions."""

from itertools import combinations
from flint import fmpq as Q, fmpq_mat as Matrix
import json
from direct import cross, metric, orientation, density, check, POINT, P as FRAME, audit

GRAPHS = audit["GRAPHS"]


def factor(index, t, p):
    edges, B, C, _ = orientation(index)
    W = Matrix([[x / Q(y) for x in row] for row, y in zip(B.tolist(), t)])
    flow = W * (B.transpose() * W).inv() * Matrix([[0, 0]] * 10 + [list(x) for x in p[:3]])
    y = flow.tolist()
    cuts = [(4, 5), (4, 6), (4, 7), (5, 6), (5, 7)]
    vec = [(1, 0, 0), (-1, -1, 0), (0, 1, 0), (1, 1, 1), (0, -1, -1)]
    vectors = [
        vec[cuts.index((x[0], x[-1]))] for x in GRAPHS[index]["chains"] if x[0] in (4, 5) for _ in x[1:]
    ]
    rights = Matrix(vectors).transpose().tolist()
    r = Matrix(rights[:2])
    A = Matrix(
        [
            [0, 1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0],
            [-1, 0, 1, 1, 1, 0, 1, -1, 0, 0, 0, 1],
            [0, 0, 0, 0, 0, -1, 1, 0, 0, -1, 0, 1],
        ]
    )
    U = metric(C, t).det()
    a = metric(A, t[:12]).det()
    core = metric(r, t[12:])
    b = core.det()
    inv = core.inv()
    shear = inv * Matrix(
        [[sum(g * x * y for g, x, y in zip(w, rights[2], t[12:]))] for w in rights[:2]]
    )
    T = t[1] * t[3] * (t[6] * t[9] - t[5] * t[11])
    delta = cross(p[0], p[1])
    P = [x + y for x, y in zip(p[0], p[1])]
    beta = cross(y[8], P)
    F = delta * T / a
    R = U / (a * b)
    X = beta * R + F
    H = [[z * q[h] for z, q in zip(row, y[12:])] for h in range(2) for row in rights[:2]]
    u = Q(0)
    v = Q(0)
    for j, k in combinations(range(6), 2):
        hol = Matrix([[v for i, v in enumerate(row[:6]) if i not in (j, k)] for row in H]).det()
        weight = hol * (-1) ** (j + k + 1) / t[18]
        h1, h2 = Matrix([vectors[j][:2]]), Matrix([vectors[k][:2]])
        z = weight * cross(vectors[j], vectors[k])
        u += z * (h1 * inv * h2.transpose())[0, 0]
        v += z * (vectors[j][2] - (h1 * shear)[0, 0]) * (vectors[k][2] - (h2 * shear)[0, 0])

    # Nonzero denominators and full rank at a rational point justify working generically.
    alpha = -cross(y[0], P)
    gamma = cross(y[1], P)
    c1 = cross(y[9], P) + cross(y[0], y[8])
    c0 = cross(y[0], y[9])
    check(
        alpha * beta * (alpha - gamma) * delta * T * X * (c1 * c1 - 4 * c0 * beta),
        "left generic conditions",
    )
    check(Matrix(H).rank() == 4, "right kernel")
    sign = 1 if index in (418, 419) else -1
    predicted = sign * Q(3, 8) * X * F**2 / (T * R**2) * (X * u + (X + 4 * F) / R * v) / U**2
    check(predicted, "Signed witness")
    return predicted, dict(
        U=str(U),
        A=str(a),
        B=str(b),
        beta=str(beta),
        delta=int(delta),
        X_times_B=str(X * b),
        L=str(u * b),
        Q=str(v * b * b),
        sign=sign,
    )


def verify():
    frames = (
        [FRAME[i] for i in (0, 2, 1, 3)],
        [(3, 1), (-1, 2), (-2, -4), (0, 1)],
        [(1, 2), (-2, 1), (1, 1), (0, -4)],
    )
    results = {}
    for index in range(418, 422):
        values = []
        for n, p in enumerate(frames):
            value, info = factor(index, POINT, p)
            actual, U = density(index, POINT, p, omit=9 * n)
            check(value == actual and info["U"] == str(U), ("Contraction", index, n))
            values.append(dict(info, facet=9 * n, density=str(actual)))
        results[index] = values
    return results


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

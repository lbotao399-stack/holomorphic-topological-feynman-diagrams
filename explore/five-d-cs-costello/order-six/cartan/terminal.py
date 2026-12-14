"""Three-vertex terminal elimination and four fixed signs in class 1095."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat
import json
import sympy as sy


def evaluate(T, t, i):
    path = {
        1017: [2, 8, 6, 4, 3, 5, 7, 0, 1],
        1709: [0, 6, 7, 8, 5, 3, 4, 2, 1],
        596: [1, 3, 4, 6, 8, 7, 5, 0, 2],
        542: [0, 3, 5, 7, 8, 6, 4, 1, 2],
    }[i]
    expected = (
        [(j, j + 1) for j in range(4)]
        + [(j, 6) for j in range(5)]
        + [(j, 7) for j in range(1, 5)]
        + [(4, 8), (5, 8), (4, 5), (0, 5), (5, 6)]
    )
    edges = dm.tri.diags(T)
    assert sorted(tuple(sorted((path[a], path[b]))) for a, b in expected) == list(edges)
    C = Mat([[int(x == q) - int(y == q) for x, y in edges] for q in path])
    W = Mat([[w * int(i == j) for j, w in enumerate(t)] for i in range(18)])
    G = C * W * C.transpose()

    def sub(M, I, J):
        return Rat([[M[i, j] for j in J] for i in I])

    rows = (1, 2, 3, 4, 5, 6)
    U = sub(G, rows, rows).det()
    X = prod(-G[j, j + 1] for j in range(4))
    rim = (1, 2, 3)
    m = X / sub(G, rim, rim).det()
    M = sub(G, range(9), range(9)) - sub(G, range(9), rim) * sub(
        G, rim, rim
    ).inv() * sub(G, rim, range(9))
    pos = -sub(M, rows[3:], rows[3:]).inv() * sub(M, rows[3:], (0, 8, 7))
    (p, q, z0), (r, s, y), (h, k, l) = pos.tolist()
    t0 = -G[4, 5]
    sig = -G[5, 6]
    phi = G[5, 5]
    w = -G[0, 5]
    v0 = -G[0, 6]
    c = q / k
    R = r / p
    S = z0 / y
    u = -G[4, 8] / k
    v = -G[5, 8] / k
    H = M[6, 6]
    d = -M[4, 6]
    h0 = -M[0, 6]
    b0 = -M[7, 6] / y
    za = u + R * v
    zb = v + S * u
    D = phi * u + t0 * v
    Pi = (sig * u * w + D * h0) / m
    K = Pi + c * D
    B = (h0 + c * m) / p
    assert phi > sig > 0 and H > sig and h0 > 0 and b0 > 0 and d > 0
    J = d * Pi + H * D - sig * sig * u
    Q = sig * v * zb
    FQ = Q * (2 * Q + 3 * b0 * K)
    FW = sig * u * za * (3 * Q + 2 * b0 * K) + J * B * v * zb
    FD = m * K * (4 * Q + b0 * K) / p
    Y = 3 * p * k**4 * y**2 * X**2 * U**2
    values = (-sub(G, rim, rim).inv() * sub(G, rim, [0, 4, 6, 7])).tolist() + [
        [0, 1, 0, 0]
    ]

    def transfer(x, y, I):
        if not I:
            return 0
        return (sub(G, [x], I) * sub(G, I, I).inv() * sub(G, I, [y]))[0, 0]

    Ysum = 0
    assert min(FQ, FW, FD) > 0
    z = (2 * Q + b0 * K) / (3 * (4 * Q + b0 * K))
    assert 0 < 3 * z < 1
    det = sub(M, rows[3:], rows[3:]).det()
    bQ = -M[4, 7]
    bH = -M[6, 7]
    for j in range(1, 5):
        A, C, F, Bi = values[j - 1]
        fL = transfer(7, 6, list(range(1, j)))
        a0 = C * fL / m
        a1 = (
            (C * (sig * v + c * D) + A * det / m) * fL
            + (c * C + F) * (det * Bi / C + sig * v * bQ - D * bH)
        ) / (m * K)
        assert a0 >= 0 and a1 > 0
        if j < 4:
            remaining = list(range(j + 1, 4))
            right = transfer(7, 6, remaining)
            arm = transfer(4, 6, remaining)
            assert arm * Bi >= C * right
            assert A * det > m * D * F
            assert det * Bi > D * C * (bH - fL)
        Ysum -= G[j, 7] * ((1 - (j - 1) * z) * a0 + (j - 1) * z * a1)
    act = density(T, t)
    pred = (
        Y
        * {
            1017: k * v * FW / y,
            1709: -k * u * FQ / p,
            596: (w * FW + v0 * FD) / y,
            542: -Ysum * FD / y,
        }[i]
    )
    assert act == pred and act.denominator == 1
    return dict(
        U=int(U),
        generic=bool(
            p * k - h * q
            and q * l - z0 * k
            and all((ai * k + (p * k - h * q) * ci) for ai, ci, gi, bi in values)
        ),
        direct=int(act),
    )


def contractions():
    A, R, B, S, C, D, t, d, s, x, y, z = sy.symbols("A R B S C D t d s x y z")
    a = B * C - S
    b = B * D - 1
    L = A * d + R * t
    F = B * s + S * t
    N = C * d + D * s
    K = sy.Matrix([[L, -t, -d], [-t, F, -s], [-d, -s, N]])
    Q = K.adjugate()
    w = sy.Matrix([1, 0, -C])
    v = Q * w
    r = sy.Matrix([x, y, z])
    T = a * d + b * s
    u = C * L - D * t - d
    V = D * F - C * t - s
    X = u + R * V
    Y = V + S * u
    Z = s * V * Y
    J = s * u * X
    G = A * N - d - R * s
    det = (A * C - 1) * a * K.det()
    for M, t0, t1 in [
        (sy.diag(1, 0, 0), -(Z**2), -3 * T * Z),
        (sy.diag(0, 1, 0), Z * J, d * G * V * Y + 2 * J * T),
        (K.diff(d), det * Z, det * T),
    ]:
        P = sy.Matrix.hstack(
            K.diff(t) * r, (a * K.diff(s) - b * K.diff(d)) * r, M * r
        ).det()
        P1 = (
            sum(Q[i, j] * sy.diff(P, r[i], r[j]) for i in range(3) for j in range(3))
            / 2
        )
        assert sy.expand(P.subs(dict(zip(r, v))) - t0) == 0
        assert sy.expand(P1.subs(dict(zip(r, v))) - t1) == 0


if __name__ == "__main__":
    contractions()
    disks = dm.tri.tri(6)
    controls = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    data = {
        i: [evaluate(disks[i], t, i) for t in controls] for i in [1017, 1709, 596, 542]
    }
    assert all(any(r["generic"] for r in row) for row in data.values())
    print(json.dumps(data, indent=2))

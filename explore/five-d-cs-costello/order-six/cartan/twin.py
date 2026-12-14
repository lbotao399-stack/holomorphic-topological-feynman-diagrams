"""Terminal Gaussian contraction for the twin chains in disk 1082."""

from fan import dm, density, Mat, prod
from flint import fmpq_mat as Rat
import json


def test(TD, t):
    E = dm.tri.diags(TD)
    chains = [(0, 3, 5, 7), (0, 6, 8, 7)]
    expected = [(4, 0), (4, 7)]
    for i, T in enumerate(chains, 1):
        expected.extend(zip(T, T[1:]))
        expected.extend((i, j) for j in T[1:])
        expected.extend((4, j) for j in T[1:-1])
    assert sorted(tuple(sorted(e)) for e in expected) == list(E)
    V = Mat([[int(x == j) - int(y == j) for x, y in E] for j in range(9)])
    W = Mat([[t[x] * int(x == j) for x in range(18)] for j in range(18)])
    G = Rat(V * W * V.transpose())

    def sub(I, J):
        return Rat([[G[i, j] for j in J] for i in I])

    rim = (3, 5, 6, 8)
    TQ = (7, 4)
    P = (0, 1, 2)
    xx = [prod(-G[i, j] for i, j in zip(T, T[1:])) for T in chains]
    N = sub(rim, rim)
    m1, m2 = [x / sub(R, R).det() for x, R in zip(xx, [(3, 5), (6, 8)])]
    M = sub(TQ, TQ) - sub(TQ, rim) * N.inv() * sub(rim, TQ)
    L = -sub(TQ, P) + sub(TQ, rim) * N.inv() * sub(rim, P)
    Delta = M.det()
    U = Delta * N.det()
    D = M.inv()
    pos = D * L
    (a, p), (d1, l1), (d2, l2) = pos.transpose().tolist()
    (m, b1, b2), (v, g1, g2) = L.tolist()
    u = -M[0, 1]
    assert m == m1 + m2 and min(v, g1, g2, b1, b2, m1, m2) > 0
    k1 = Delta * l2
    k2 = Delta * l1
    t1 = d2 / l2
    t2 = d1 / l1
    r1 = a - p * t1
    r2 = a - p * t2
    z1 = d1 - l1 * t1
    w1, w2 = g2 / k1, g1 / k2
    W11 = (g2 + t1 * b2) / k1
    W22 = (g1 + t2 * b1) / k2
    W12 = (g2 + t2 * b2) / k1
    assert W12 == (g1 + t1 * b1) / k2
    Phi1 = m1 * W11 - r1
    Phi2 = m2 * W22 - r2
    assert Phi1 * k1 == v * b2 - m2 * g2 + m1 * b2 * t1
    assert Phi2 * k2 == v * b1 - m1 * g1 + m2 * b1 * t2
    assert min(Phi1, Phi2, v * b2 - m2 * g2, v * b1 - m1 * g1) > 0
    assert g1 * W11 + t1 * z1 == w1 * (g1 + t1 * b1)
    H = w1 * Phi2 + 2 * m2 * W12 * w2
    R = 3 * (Phi1 * H + 2 * m1 * m2 * W12**2 * w1)
    e0 = G[3, 0] * G[3, 5] / G[3, 3]
    f0 = -G[5, 7]
    g0 = G[3, 1] * G[3, 4] / G[3, 3]
    S0 = G[5, 5] - G[5, 3] ** 2 / G[3, 3]
    u0 = -G[5, 1] + G[3, 5] * G[3, 1] / G[3, 3]
    v0 = -G[5, 4] + G[3, 5] * G[3, 4] / G[3, 3]
    assert m1 == e0 * f0 / S0 and g1 == g0 + u0 * v0 / S0
    C = f0 / S0
    r = (e0 + f0 * r1) / S0
    s = (v0 + f0 * t1) / S0
    z = (u0 + f0 * z1) / S0
    K2 = C * g0 * R + (r * g0 + m1 * s * z / C) * H
    K3 = g1 * R + 2 * (r1 * g1 + m1 * t1 * z1) * H
    lower = g0 * ((2 * k1 * Phi1 + m1 * g2) * f0 + e0 * (k1 - f0 * v0 * b2 / S0))
    assert S0 * k1 * (3 * C * g0 * Phi1 + r * g0 + m1 * s * z / C) > lower > 0
    assert min(K2, K3) > 0
    common = U**5 * l1**2 * l2**3 * m1 * m2 / prod(xx)
    I2 = -G[5, 1] * common * K2
    I3 = -G[7, 1] * common * K3
    actual = density(TD, t)
    assert actual == -I2 - I3 and min(I2, I3) > 0
    return dict(direct=int(actual), first=str(-I2), second=str(-I3))


if __name__ == "__main__":
    TD = dm.tri.tri(6)[1082]
    settings = [[1] * 18, list(range(1, 19)), [j * j % 23 + 1 for j in range(18)]]
    print(json.dumps([test(TD, t) for t in settings], indent=2))

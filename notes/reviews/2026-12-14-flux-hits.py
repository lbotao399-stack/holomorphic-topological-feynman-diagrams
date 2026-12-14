"""Three-component grounded direction matrices for every intermediate valence."""

from flint import fmpz_mat
from fractions import Fraction
from collections import Counter
from hashlib import sha256
import json


def core(g, k):
    E = [(0, 1), (1, 2), (2, 3), (3, 0)]
    # Keep 1 as the flux, then grow from the other ground edge.
    x, y = 0, 3
    for s in range(1, g):
        if s == k - 1:
            x, y = (2, 3) if s == 1 else (2 * s, 2 * s + 1)
        assert (x, y) in E or (y, x) in E
        u, v = 2 * s + 2, 2 * s + 3
        E.extend(((x, u), (u, v), (v, y)))
        x, y = (0, u) if s + 1 < k - 1 else (u, v)
    assert len(E) == 3 * g + 1
    deg = Counter(z for e in E for z in e)
    assert deg[0] == k and deg[1] == 2
    labels = sorted(z for z in deg if z > 1 and deg[z] == 2)
    assert len(labels) == k
    assert all(deg[z] in [2, 3] for z in deg if z > 1)
    seen = {2}
    for _ in deg:
        for a, b in E:
            if min(a, b) >= 2 and {a, b} & seen:
                seen.update((a, b))
    assert seen == set(deg) - {0, 1}
    return E, labels


def certificate(g, k):
    E, labels = core(g, k)
    n = 2 * g + 1
    D = fmpz_mat([[int(a == j) - int(b == j) for j in range(1, n + 1)] for a, b in E])
    L = D.transpose() * D
    den = int(L.det())
    inv = L.inv() * den
    A = fmpz_mat([[int(z) for z in row] for row in inv.tolist()])
    assert A * L == fmpz_mat([[den * int(i == j) for j in range(n)] for i in range(n)])
    P = [[0] * 3 for _ in range(n)]
    for j in labels:
        # Quotient tangent then the two remaining normal directions.
        P[j - 1] = [
            1 + sha256(f"polarization {j} {i}".encode()).digest()[0] % 37
            for i in range(3)
        ]
    for i in (1, 2):
        P[0][i] = -sum(p[i] for p in P)
    Y = D * A * fmpz_mat(P)
    assert D.transpose() * Y == den * fmpz_mat(P)
    # Zero length variation on edge 0. Endpoint potentials are variables first.
    R = fmpz_mat(3 * len(E), 3 * len(E))
    for e in range(len(E)):
        for j in range(3):
            for r in range(n):
                R[3 * e + j, 3 * r + j] = D[e, r]
            if e:
                R[3 * e + j, 3 * n + e - 1] = -Y[e, j]
    d = int(R.det())
    assert d != 0, (g, k)
    return [g, k, labels, den, str(Fraction(d, den ** (len(E) - 1)))]


if __name__ == "__main__":
    print(
        json.dumps(
            [certificate(g, k) for g in range(1, 11) for k in range(2, g + 2)], indent=1
        )
    )

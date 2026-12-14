"""Symbolic two-generator frames and fixed-direction truncated factorizations."""

import json
from math import comb
from hashlib import sha256
from flint import fmpq_mat, fmpq_mpoly_ctx
import sympy as sp


def frames(k):
    I = sp.eye(k)

    def E(i, j):
        out = sp.zeros(k)
        out[i - 1, j - 1] = 1
        return out

    C = sum((E(i + 1, i) for i in range(1, k)), sp.zeros(k)) + (-1) ** (k - 1) * E(1, k)
    z = sp.symbols("z1:4")
    U = I + E(1, 2) + sum((v * E(k, i + 3) for i, v in enumerate(z)), sp.zeros(k))
    V = C * U * C.T

    def check(X, Y, target):
        # All arguments are identity plus square-zero matrices.
        assert (X - I) ** 2 == sp.zeros(k) and (Y - I) ** 2 == sp.zeros(k)
        assert sp.expand(X * Y * (2 * I - X) * (2 * I - Y)) == target

    check(U, V, I + E(1, 3))
    assert C * (I + E(1, 3)) * C.T == I + E(2, 4)
    check(U, I + E(2, 4), I + E(1, 4))
    for i, v in enumerate(z):
        check(U, I + E(i + 3, 2), I + v * E(k, 2))
    distance = {0: 0}
    pending = [0]
    for j in pending:
        for step in (2, 3):
            r = (j + step) % k
            if r not in distance:
                distance[r] = distance[j] + 1
                pending.append(r)
    assert len(distance) == k
    return max(distance.values())


ctx = fmpq_mpoly_ctx.get(("x", "y", "z"))
x, y, z = ctx.gens()
unit = 1 + x * 0
zero = x * 0


def test(n, D):
    # P-I has entries a,b,c,d. Full determinant is 1+t(a+d)+t²(ad-bc).
    a = 1 + (x + y + z) ** D
    b = 2 + (x + 2 * y + 3 * z) ** D
    c = (3 * x + y - 2 * z) ** D
    d = -1 + (x - 3 * y + z) ** D
    if D == 1:
        # Replace with a rank-one P to include a singular input at t=1.
        a, b, c, d = x - 1, y + 1, 2 * x, 2 * y + 1
    m = n * D
    L = comb(m + 2, 2)
    target = [unit, a + d, a * d - b * c] + [zero] * (n - 2)
    H = [[unit] + [zero] * n for _ in range(L)]
    axes = [x + 2**q * y + 2 ** ((m + 1) * q) * z for q in range(L)]

    def multiply():
        out = [unit] + [zero] * n
        for terms in H:
            for i in reversed(range(1, n + 1)):
                out[i] = sum((out[i - j] * terms[j] for j in range(i + 1)), zero)
        return out

    stamp = []
    for j in range(1, n + 1):
        residual = target[j] - multiply()[j]
        for h in range(j * D + 1):
            idx = [(h - p - q, p, q) for p in range(h + 1) for q in range(h - p + 1)]
            powers = [v**h for v in axes[: len(idx)]]
            mat = fmpq_mat([[u[i] for u in powers] for i in idx])
            column = mat.solve(fmpq_mat([[residual[i]] for i in idx]))
            for q, v in enumerate(powers):
                value = column[q, 0]
                H[q][j] = H[q][j] + v * value
                if value:
                    stamp.append((j, h, q, str(value)))
        assert multiply()[: j + 1] == target[: j + 1]
    assert max(v.total_degree() for row in H for v in row) <= m
    return dict(
        n=n,
        D=D,
        directions=L,
        slots=m * L,
        active=len(stamp),
        digest=sha256(json.dumps(stamp).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                maximum_path=[frames(k) for k in range(7, 26)],
                tests=[test(n, D) for n, D in ((5, 1), (3, 2), (2, 3))],
            ),
            indent=2,
        )
    )

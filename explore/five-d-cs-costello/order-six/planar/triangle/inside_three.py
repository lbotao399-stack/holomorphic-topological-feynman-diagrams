"""Exact signs and bounds for the singleton containing an octahedron."""

import marked_four as m
from math import prod
import numpy as np
from itertools import combinations, permutations
from flint import arb, ctx
import elementary_four as ef
from hashlib import sha256
import json
import sys

T = m.tri.tri(4)[9]
I = [(0, 3), (0, 4), (1, 3), (1, 5), (3, 4), (3, 5), (4, 5), (4, 6), (5, 6)]
E = [(a if a != 6 else 2, b if b != 6 else 2) for a, b in I]
C = m.Poly.get(tuple("abcdefghi"))
V = C.gens()


def det(M):
    return sum(
        m.tri.sign(p) * prod(M[i][j] for i, j in enumerate(p))
        for p in permutations(range(len(M)))
    )


def minor(M, i, j):
    return (-1) ** (i + j) * det(
        [[v for y, v in enumerate(row) if y != j] for x, row in enumerate(M) if x != i]
    )


def forms(v):
    L = [[0] * 6 for i in range(6)]
    for t, (a, b) in zip(v, E):
        L[a][a] += t
        L[b][b] += t
        L[a][b] -= t
        L[b][a] -= t
    G = [r[3:] for r in L[3:]]
    U = det(G)
    R = [[minor(G, i, j) for j in range(3)] for i in range(3)]
    Y = [[int(i == j) * U for j in range(3)] for i in range(3)] + [
        [-sum(x * L[k + 3][j] for k, x in enumerate(row)) for j in range(3)]
        for row in R
    ]
    g = [-sum(x * y[k] for x, y in zip(L[2], Y)) for k in range(2)]
    return G, U, R, Y, g


G, U, R, Y, g = forms(V)

J = m.Z([[int(a == i) - int(b == i) for i in range(3, 6)] for a, b in E])


def arr():
    t = []
    for a, b in combinations(range(8), 2):
        M = [j for j in range(8) if j != a and j != b]
        A = [
            ((-1) ** k)
            * int(
                m.Z([[int(J[i, q]) for q in range(3) if q != k] for i in (a, b)]).det()
            )
            for k in range(3)
        ]
        t.append((a, b, M, [m.tri.sign([a, b] + M) * c for c in A]))
    return t


X = arr()


def value(v):
    G, U, R, Y, g = forms(v)
    A = J * m.Z(R)
    Q = A * J.transpose()
    h = [
        [J[k, j] * (Y[a][l] - Y[b][l]) for j in range(3) for l in (1, 2)]
        for k, (a, b) in enumerate(E)
    ]
    P = [0] * 3
    S = [0] * 3
    for a, b, M, R0 in X:
        z = int(m.Z([h[k] for k in M]).det())
        for k, c in enumerate(R0):
            if c:
                P[k] += c * z * int(A[a, k] * A[b, k])
                S[k] -= c * z * int(Q[a, b])
    for k in range(3):
        assert P[k] % (U**5 * v[-1]) == 0 and S[k] % (U**4 * v[-1]) == 0
        P[k] //= U**5 * v[-1]
        S[k] //= U**4 * v[-1]
    return P + S


def dense(d, r):
    if r == 0:
        yield ()
    else:
        for i in range(d + 1):
            for k in dense(d - i, r - 1):
                yield (i,) + k


def interpolate():
    g = {k: value([t + 1 for t in k] + [1]) for k in dense(7, 8)}
    assert len(g) == 6435
    for i in range(8):
        for k in g:
            if k[i]:
                continue
            X = [g[k[:i] + (x,) + k[i + 1 :]] for x in range(8 - sum(k))]
            for step in range(1, len(X)):
                for j in range(len(X) - 1, step - 1, -1):
                    for b in range(6):
                        z = X[j][b] - X[j - 1][b]
                        assert z % step == 0
                        X[j][b] = z // step
    out = [C.constant(0) for _ in range(6)]
    for k, w in g.items():
        if not any(w):
            continue
        mon = prod(V[i] - t * V[8] for i, r in enumerate(k) for t in range(1, r + 1))
        for b, c in enumerate(w):
            if c:
                out[b] += c * mon * V[8] ** (6 + b // 3 - sum(k))
    assert value([2] * 9) == [int(x(*[2] * 9)) for x in out]
    return out


def check_raw(P):
    checks = []
    edges = m.tri.diags(T)
    for j in range(5):
        t = {
            e: 1 + ((7 * k + j * k * k + 3 * j) % 9 if j else 0)
            for k, e in enumerate(edges)
        }
        a = [t[e] for e in I]
        u = int(U(*a))
        total = m.Q(t[0, 6] + t[1, 6] + t[2, 6]) + m.Q(sum(g)(*a), u)
        z = m.Q(t[2, 6]) / total
        F = m.values(T, [m.Q(t[e]) for e in edges])
        for i in range(3):
            p = m.Q(Y[i + 3][2](*a), u)
            sigma = m.Q(R[i][i](*a), u) + p * p / total
            num = (
                p
                * z**3
                * (4 * int(P[i](*a)) + 2 * int(P[i + 3](*a)) * sigma)
                / (sigma**2 * 4 * total**3 * u**5)
            )
            assert F[i] == num * (2 * (total * u) ** 5 * (sigma * total * u) ** 2)
        checks.append(F[:3])
    return checks


def correction(x, B, models, source):
    # Upper bound the Gaussian mean of the squared harmonic ratio.
    scale = 1 << 14
    b = np.rint(x * scale).astype(np.int64)
    L = np.rint(B * scale).astype(np.int64)
    den = arb(1)
    half = [arb(0) for _ in range(8)]
    for _, z in models[1:]:
        z = z[:, :8]
        vals = [(arb(int(v)) / scale).exp() for v in z @ b]
        S = sum(vals)
        den *= S
        for k in range(8):
            half[k] += sum(t for t, d in zip(vals, z[:, k]) if d) / (2 * S)
    W = source[:, :8]
    shifts = [sum(c * int(d) for c, d in zip(half, row)) for row in L.T]
    num = sum(
        (
            arb(int(v)) / scale
            + sum((int(c) - d) ** 2 for c, d in zip(row, shifts)) / scale**2
        ).exp()
        for v, row in zip(W @ b, W @ L)
    )
    return num**2 / den


def cost(P, models, source, lower):
    rows = []
    for e, c in P.terms():
        assert c > 0 and sum(e) == 12
        rows.append(tuple(map(int, e)) + (int(c),))
    tab = np.array(rows, dtype=np.int64)
    z = models[0][1]
    swaps = []
    for i in range(8):
        E0 = np.eye(9, dtype=np.int64)
        f, h = np.where((z[:, None] - z[None] == E0[i] - E0[-1]).all(2))
        assert len(f)
        swaps.append((f, h))
    rng = np.random.default_rng(211)
    orders = [
        ef.conditional(order, models)
        for order in (np.arange(9), *[rng.permutation(9) for _ in range(15)])
    ]
    total = arb(0)
    for j in range(0, len(tab), 256):
        batch = tab[j : j + 256]
        a, c = batch[:, :9] + 1, batch[:, 9]
        x, inv, p, mu = ef.laws(a, models)
        if lower:
            x, L, mu = ef.fit(a, x, inv, mu, models)
            for i in range(len(c)):
                r = slice(i, i + 1)
                val = ef.gaussian(a[r], c[r], x[r], L[r], [u[r] for u in mu], models)
                total += val / (1 + correction(x[i], L[i], models, source) / 13)
        else:
            weights = ef.balance(a, p, models, swaps)
            total += arb(ef.holder_bound(weights, c, orders)) / 2**100
    total *= 512 / (arb(40) * 693 * arb.pi() ** 2)
    assert total > 0
    rounded = (
        (total * 10**12).floor() if lower else (total * 10**12).ceil()
    ).unique_fmpz()
    return dict(
        terms=len(rows),
        integer=int(rounded),
        sha256=sha256(tab.astype("<i8").tobytes()).hexdigest(),
    )


def verify():
    assert (
        ctx.prec >= 128
        and ef.N == 65536
        and ef.holder.B == 2**48
        and (2 * arb.pi()).log() * ef.N < 173779 * arb(2).log()
    )
    P = interpolate()
    checks = check_raw(P)
    assert [len(v) for v in P] == [10] * 3 + [204] * 3
    assert all(max(p.coeffs()) < 0 for p in P[:3]) and all(
        min(p.coeffs()) > 0 for p in P[3:]
    )
    # Reflection exchanging 0 and 1, 4 and 5.
    Q = [V[i] for i in [2, 3, 0, 1, 5, 4, 6, 8, 7]]
    assert P[1].compose(*Q) == P[2] and P[4].compose(*Q) == P[5]
    assert R[1][1].compose(*Q) == R[2][2] and Y[4][2].compose(*Q) == Y[5][2]
    assert U.compose(*Q) == U and g[0].compose(*Q) == g[1]
    copies = []
    for i, T0 in enumerate(m.tri.tri(4)):
        f = next(m.maps(T, T0), None)
        if f:
            mapping, _ = f
            copies.append([i, mapping[3], mapping[4], mapping[5]])
    assert [i[0] for i in copies] == [9, 48, 51]
    out = []
    for i in range(2):
        D = R[i][i]
        p = Y[i + 3][2]
        signed = (P[i + 3] * D + 2 * P[i] * U) * p
        models = [(5, ef.matrix(U)), (2, ef.matrix(D)), (0.5, ef.matrix(sum(g)))]
        source = ef.matrix(p)
        table = []
        for j in [1, -1]:
            H = C.from_dict({k: j * c for k, c in signed.terms() if j * c > 0})
            table.append(cost(H, models, source, j > 0))
        table.append(cost(P[i + 3] * D * p, models, source, False))
        lo, neg, hi = [u["integer"] for u in table]
        sq = (8 * lo) // 49 - ((103 * neg + 194) // 195)
        assert lo > neg and sq > 0
        out.append(
            dict(
                mark=3 + i,
                costs=table,
                bare=[lo - neg, hi],
                square=[sq, (103 * hi + 194) // 195],
            )
        )
        print(out[-1], file=sys.stderr, flush=True)
    return dict(units="10^-12", placements=copies, controls=checks, rows=out)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

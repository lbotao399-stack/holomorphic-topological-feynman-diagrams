"""Exact anchored polynomial curls and two independent primitives for the marked triangles."""

from flint import fmpz_mpoly_ctx as C
import itertools as it
from math import prod

R = C.get([*"xyzabcdefghi"])
p = R.gens()[:3]
k = [R.gens()[3 * i + 3 : 3 * i + 6] for i in range(3)]
I = range(3)
eps = {
    s: (-1) ** sum(a > b for a, b in it.combinations(s, 2)) for s in it.permutations(I)
}


def jac(k, a, i, j):
    return int(a == i) * (k[j] - p[j]) - int(i == j) * p[a]


def hess(k, a, i, j, t):
    return int(a == i) * k[t] * k[j] - p[a] * (
        int(i == j) * (k[t] - p[t]) + int(i == t) * (k[j] - p[j])
    )


def local(k, a, i, l):
    return 3 * k[i] * k[l] * k[a] + 2 * (
        p[i] * k[l] * k[a] + p[l] * k[i] * k[a] - 4 * p[a] * k[i] * k[l]
    )


def source(A):
    out = [[R.constant(0) for _ in I] for _ in I]
    for (i, j, r), sgn in eps.items():
        mats = [
            [[jac(k[0], A[0], a, b) for b in I] for a in I],
            [[hess(k[1], A[1], a, b, i) for b in I] for a in I],
            [[hess(k[2], A[2], a, b, j) for b in I] for a in I],
        ]
        out[0][r] += sgn * prod(sum(M[a][a] for a in I) for M in mats)
        out[1][r] += sgn * sum(
            prod(mats[t][a[t]][a[(t + h) % 3]] for t in I)
            for a in it.product(I, repeat=3)
            for h in (1, 2)
        )
        for (a, b, c), sign in eps.items():
            combined = [k[b][l] + k[c][l] for l in I]
            out[2][r] -= (
                sgn
                * p[j]
                * sign
                * (
                    k[c][A[b]] * local(combined, A[c], A[a], i)
                    - k[b][A[a]] * local(k[c], A[c], A[b], i)
                )
            )
    return out


def anchor(F):
    while True:
        fix = [{} for _ in I]
        diff = [[{} for _ in I] for _ in I]
        done = True
        for r in I:
            for mon, val in F[r].to_dict().items():
                if any(mon[3:6]):
                    done = False
                    i = next(i for i in I if mon[i + 3])
                    ex = list(mon)
                    ex[i + 3] -= 1
                    diff[i][r][tuple(ex)] = val
                else:
                    fix[r][mon] = val
        if done:
            return F
        F = list(map(R.from_dict, fix))
        for i in I:
            T = list(map(R.from_dict, diff[i]))
            for j in I:
                F[j] += (-k[1][i] - k[2][i] + p[i]) * T[j] + p[i] * sum(
                    p[q] * T[j].derivative(q) for q in I
                )
                F[i] += p[j] * T[j]


def curl(F):
    return [F[i].derivative((i + 1) % 3) - F[(i + 1) % 3].derivative(i) for i in I]


def primitive(A):
    x, y, z = (p[a] for a in A)
    d, e, f = (k[1][a] for a in A)
    g, h, i = (k[2][a] for a in A)
    first = x * (4 * (y * i + z * e) - 3 * e * i) + (d + g) * (
        -16 * y * z + 6 * (y * i + z * e) - 3 * e * i
    )
    second = (
        (x + d + g) * (e * i - 2 * f * h)
        - 2 * d * (y * i - 2 * z * h + h * i)
        - 2 * g * (z * e - 2 * y * f + e * f)
    )
    det = sum(s * p[i] * k[1][j] * k[2][r] for (i, j, r), s in eps.items())
    return det * first, det * second


def check(A):
    F, G, H = map(anchor, source(A))
    for S in F, G, H:
        for f in S:
            assert all(sum(m) == 5 and sum(m[3:6]) == 0 for m in f.monoms())
    W = curl(F)
    assert any(W)
    assert [2 * r for r in curl(G)] == W
    assert curl(H) == [-3 * r for r in W]
    X, Y = primitive(A)
    for i in I:
        assert X.derivative(i) == 3 * F[i] + H[i]
        assert Y.derivative(i) == 2 * G[i] - F[i]
    return [sum(map(len, e)) for e in (F, G, H, W)] + [len(X), len(Y), len(X + 2 * Y)]


if __name__ == "__main__":
    import json

    terms = {"".join(str(a + 1) for a in A): check(A) for A in it.product(I, repeat=3)}
    print(
        json.dumps(
            dict(
                labels=["T0", "T1", "pair", "curl0", "X", "Y", "X+2Y"],
                terms=terms,
                totals=list(map(sum, zip(*terms.values()))),
            ),
            indent=2,
        )
    )

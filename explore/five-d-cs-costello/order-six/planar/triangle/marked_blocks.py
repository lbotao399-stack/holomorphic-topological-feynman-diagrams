"""Exact block comparison with the unreduced marked primitive at order six."""

from collections import Counter
from hashlib import sha256
from math import factorial
import json

import numpy as np
from flint import fmpq_mat as M
from fractions import Fraction
from height_degree import stress
from static import residue, involutions
from support import sample, separator_sets
from tri import tri, diags, sign, orientation

P = 1_000_003


def mod(x):
    return int(x.numerator) * pow(int(x.denominator), -1, P) % P


def array(A):
    return np.array([[mod(x) for x in row] for row in A.tolist()], dtype=np.int64)


def metric(C, t):
    return C.transpose() * M([[a * b for b in row] for a, row in zip(t, C.tolist())])


def frame(T, t, layers):
    h = 6
    E = diags(T)
    C = M([[int(i == u) - int(i == v) for i in range(3, 3 + h)] for u, v in E])
    X = M([[int(i == u) - int(i == v) for i in (1, 2)] for u, v in E])
    L = metric(C, t)
    Y = L.solve(
        -C.transpose() * M([[a * b for b in row] for a, row in zip(t, X.tolist())])
    )
    num, den = Y.numer_denom()
    points = [(0, 0), (int(den), 0), (0, int(den))] + [
        tuple(map(int, r)) for r in num.tolist()
    ]
    K, B = stress(points, T, E)
    assert orientation(T) * M(K.transpose().tolist() + B.tolist()).det() < 0
    v = (K.transpose() * K).solve(K.transpose() * M([[x] for x in t]))
    assert K * v == M([[x] for x in t])
    rows = []
    groups = []
    permutation = []
    for j, (bound, S) in enumerate(layers):
        labels = sorted(S - (layers[j + 1][1] if j + 1 < len(layers) else set()))
        bases = M([[*points[i], 1] for i in bound])
        indices = []
        for i in labels:
            bary = (M([[*points[i], 1]]) * bases.inv()).tolist()[0]
            assert min(bary) > 0
            rows.append(
                [
                    int(i == q) - (bary[bound.index(q)] if q in bound else 0)
                    for q in range(3, h + 3)
                ]
            )
            permutation.append(i)
            indices.append(len(rows) - 1)
        groups.append(indices)
    R = M(rows)
    assert R.det() == sign(permutation)
    V = R * v
    assert all(x > 0 for x in V.entries())
    H = R.inv()
    A = H.transpose() * L * H
    F = []
    blocks = []
    for G in groups:
        n = len(G)
        Q = M([[A[i, j] for j in G] for i in G])
        assert Q.det() > 0
        # Local height tangents in log-scale-first order.
        tangents = [[V[i, 0] if i in G else 0 for i in range(h)]]
        tangents.extend([[int(i == k) for i in range(h)] for k in G[1:]])
        local = []
        for a, col in enumerate(tangents):
            z = (K * H * M([[x] for x in col])).entries()
            D = metric(C, z)
            F.append(array(D))
            W = H.transpose() * D * H
            assert all(
                not W[i, j]
                for i in range(h)
                for j in range(h)
                if i not in G or j not in G
            )
            dQ = M([[W[i, j] for j in G] for i in G])
            if not a:
                assert dQ == Q
            else:
                local.append(array(dQ))
        blocks.append((G, array(Q.inv()), np.array(local)))
    J = array(L.inv())
    X = np.array(F[1:])
    W = X @ J % P
    direct = (h, J, W, W[:, None] @ X[None, :] % P)
    return direct, blocks, H, permutation


def local_terms(G, J, dQ, s):
    # Coefficient with the radial column s and j covariance pairs.
    n = len(G)
    if n == 1:
        return [int(s[0])]
    D = dQ @ J % P
    a = D @ s % P
    Z = D[:, None] @ dQ[None, :] % P
    plan, t, sg = involutions(n - 1)
    coeff = [0] * ((n + 1) // 2)
    for omitted, c in enumerate(s):
        if not c:
            continue
        keep = [i for i in range(n) if i != omitted]
        for u, v, k in plan:
            f = sg.copy()
            for j, i in enumerate(u):
                f = f * a[t[j], keep[i]] % P
            for j, (p, q) in enumerate(v):
                r = len(u) + 2 * j
                f = f * Z[t[r], t[r + 1], keep[p], keep[q]] % P
            coeff[len(v)] += (-1) ** omitted * int(c) * k * int(f.sum())
    return [x % P for x in coeff]


def check():
    total = Counter()
    shapes = Counter()
    terms = Counter()
    scale_checks = 0
    digest = sha256()
    for i, T in enumerate(tri(6)):
        layers = [((0, 1, 2), set(range(3, 9)))] + sorted(
            separator_sets(T), key=lambda p: -len(p[1])
        )
        if not all(S < T0 for (_, T0), (_, S) in zip(layers, layers[1:])):
            continue
        ts = list(map(int, sample(6, i, 23)))
        direct, blocks, H, perm = frame(T, ts, layers)
        sizes = tuple(len(g) for g, _, _ in blocks)
        for m in sorted(layers[-1][1]):
            coeff = [sign(perm)]
            scalars = []
            for G, J, dQ in blocks:
                s = np.array([mod(H[m - 3, j]) for j in G], dtype=np.int64)
                local = local_terms(G, J, dQ, s)
                scalars.append(int(s @ (J @ s % P) % P))
                coeff = [
                    int(x) % P
                    for x in np.convolve(
                        np.array(coeff, dtype=object), np.array(local, dtype=object)
                    )
                ]
            sigma = int(direct[1][m - 3, m - 3])
            assert sum(scalars) % P == sigma
            assert coeff[0]
            if len(scalars) > 1:
                # Vary just the outer scale. Sigma vanishes and the
                # scale-independent leading determinant is nonzero.
                outer = -scalars[0] * pow(sum(scalars[1:]), -1, P) % P
                assert (scalars[0] * pow(outer, -1, P) + sum(scalars[1:])) % P == 0
                scale_checks += 1
            value = (
                sum(
                    c * pow(2, 3 - j) * factorial(2 - j) * pow(sigma, j - 3, P)
                    for j, c in enumerate(coeff)
                )
                % P
            )
            target = residue(direct, m, P)
            assert value == target and value, (i, m, sizes, value, target)
            name = "".join(map(str, sizes))
            total[name] += 1
            shapes[len(sizes) - 1] += 1
            terms[name] += sum(bool(x) for x in coeff)
            digest.update(f"{i} {m} {name} {coeff} {value}\n".encode())
    assert scale_checks == 1116 and total["111111"] == 243
    n = 6
    lower = Fraction(3 ** (n - 1), 32**n * 24 ** (n * (n - 1) // 2) * factorial(n))
    upper = Fraction(3 ** (n - 1), 5 * factorial(n) * factorial(n + 1))
    return dict(
        marked=sum(total.values()),
        zero_reciprocal_tests=scale_checks,
        negative_stack_magnitude_open=[str(lower), str(upper)],
        outside_first=dict(sorted(total.items())),
        removed_scales=dict(sorted(shapes.items())),
        combined_nonzero_terms=dict(sorted(terms.items())),
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))

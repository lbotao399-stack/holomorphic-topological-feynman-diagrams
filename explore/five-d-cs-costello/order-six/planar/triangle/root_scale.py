"""Root-channel bounds from polygon completions and full modular density replay."""

import static
from tri import tri, diags
from support import separator_sets
from hashlib import sha256
import json
import numpy as np
from flint import nmod_mat as M
from collections import Counter
from math import prod

P = 1000003


def score(T):
    # Peel maximal children in every separator.
    groups = [S for _, S in separator_sets(T)] + [set(range(3, (len(T) - 1) // 2 + 3))]
    sizes = [len(S - set().union(*(U for U in groups if U < S))) for S in groups]
    assert min(sizes) > 0 and sum(sizes) == len(groups[-1])
    return sum((x - 1) // 2 for x in sizes)


def polygons(P):
    if len(P) < 3:
        yield ()
        return
    for i in range(1, len(P) - 1):
        for l in polygons(P[: i + 1]):
            for r in polygons(P[i:]):
                yield l + r + ((P[0], P[i], P[-1]),)


def bounds(T, m):
    links = {
        (t[(j + 1) % 3], t[(j + 2) % 3]) for t in T for j, x in enumerate(t) if x == m
    }
    C = [min(links)[0]]
    for _ in range(len(links) - 1):
        C.append(dict(links)[C[-1]])
    assert len(set(C)) == len(C) and (C[-1], C[0]) in links
    other = tuple(t for t in T if m not in t)
    h = (len(T) - 1) // 2

    def fill(rows):
        return tuple(tuple(x - int(x > m) for x in t) for t in other + rows)

    R = score(T)
    R0 = min(score(fill(z)) for z in polygons(C))
    center = h // 2 - 1
    return max(center - R, center - R0, (len(C) - 2) // 2), center + R


def test_disk(T, m, t):

    E = diags(T)
    h = len(E) // 3
    U = np.vstack([np.zeros((3, h), dtype=int), np.eye(h, dtype=int)])
    a, b = np.array(E).T
    C = U[a] - U[b]
    Y = np.eye(h + 3, 3, dtype=int)[:, 1:]
    A = Y[a] - Y[b]

    def solve(t):
        N = C.T @ (C * t[:, None]) % P
        I = np.array(M(N.tolist(), P).inv().tolist(), dtype=int)
        Y = -I @ (C.T @ (A * t[:, None]) % P) % P
        H = np.vstack([C.T * z for z in (A + C @ Y).T])[:, :-1] % P
        K, dim = M(H.tolist(), P).nullspace()
        assert dim == h - 1
        K = np.array(K.tolist(), dtype=int)[:, :dim].T
        det = int(M(np.vstack((K, H)).tolist(), P).det())
        kk = int(M((K @ K.T % P).tolist(), P).det())
        assert det * kk
        D = np.array([C[:-1].T @ (C[:-1] * x[:, None]) for x in K]) % P
        B = D @ I % P
        q = static.residue((h, I, B, B[:, None] @ D[None, :] % P), m, P)
        return q * det * pow(kk, -1, P) % P, I, Y

    _, I, Y = solve(t)
    r = m - 3
    H = np.r_[np.zeros(3, dtype=int), I[:, r] * pow(int(I[r, r]), -1, P) % P]
    Y = np.column_stack(((1 - Y.sum(axis=1)) % P, Y))

    def at(root, weights):
        dr = int(Y[r] @ np.array(weights)) % P
        F = np.r_[np.array(weights), Y @ np.array(weights) + (root - dr) * H[3:]] % P
        assert all(F) and dr
        f = F[a] * F[b] % P
        val, _, _ = solve(t * f % P)
        factor = prod(map(int, f[:-1])) * dr
        denominator = (
            prod(weights) ** h
            * root**3
            * prod(int(F[i]) ** 2 for i in range(3, h + 3) if i != m)
        )
        return val * factor * pow(denominator, -1, P) % P, root * pow(dr, -1, P) % P

    rows = [at(i, (1, 1, 1)) for i in range(1, h + 1)] + [at(7, (2, 3, 5))]
    Z = M([[pow(u, k, P) for k in range(h - 1)] for _, u in rows], P)
    y = M([[v] for v, u in rows], P)
    c = M(Z.tolist()[: h - 1], P).solve(M(y.tolist()[: h - 1], P))
    assert Z * c == y
    return [int(z[0]) for z in c.tolist()]


def test(h):
    cls = Counter()
    digest = sha256()
    for j, T in enumerate(tri(h)):
        shape, marks = static.structure(T)
        if marks:
            t = static.sample(h, j, 23)
        for m in marks:
            c = test_disk(T, m, t)
            l, u = bounds(T, m)
            assert [k for k, v in enumerate(c) if v] == list(range(l, u + 1)), (
                h,
                j,
                m,
                shape,
                l,
                u,
                c,
            )
            cls[l, u] += 1
            digest.update(f"{j} {m} {c}\n".encode())
    return dict(
        size=h,
        count=sum(cls.values()),
        channels=sum((u + 1 - l) * n for (l, u), n in cls.items()),
        support={f"{l}-{u}": n for (l, u), n in sorted(cls.items())},
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps([test(h) for h in (2, 4, 6)], indent=2))

"""All rooted active disks through seven interior vertices."""

from support import pairs, P
from flint import nmod_mat
import numpy as np
from hashlib import sha256
import json
from math import factorial, prod


from functools import cache
from collections import Counter
import tri


@cache
def pieces(p, b):
    if p == 2:
        return (b"",) if not b else ()
    out = []
    if b:
        for T in pieces(p + 1, b - 1):
            if any(
                0 in T[i : i + 3] and 2 in T[i : i + 3] for i in range(0, len(T), 3)
            ):
                continue
            table = bytes.maketrans(
                bytes(range(p + b)), bytes([0, p, *range(1, p), *range(p + 1, p + b)])
            )
            out.append(bytes((0, 1, p)) + T.translate(table))
    for j in range(2, p):
        for l in range(b + 1):
            left = pieces(j, l)
            right = pieces(p - j + 1, b - l)
            if not left or not right:
                continue
            a = bytes.maketrans(
                bytes(range(j + l)), bytes([*range(1, j + 1), *range(p, p + l)])
            )
            c = bytes.maketrans(
                bytes(range(p - j + 1 + b - l)),
                bytes([*range(j, p), 0, *range(p + l, p + b)]),
            )
            for L in left:
                head = bytes((0, 1, j)) + L.translate(a)
                for R in right:
                    out.append(head + R.translate(c))
    assert len(out) == tri.count(p, b)
    return tuple(out)


def separators(T):
    # split adjacent triangle components by three edges of candidate cycle
    from itertools import combinations

    table = {edge: r for r, t in enumerate(T) for edge in tri.edges(t)}
    E = [(i, j) for i, j in table if (j, i) in table and i < j]
    out = []
    for s in combinations(range((len(T) - 1) // 2 + 3), 3):
        if s == (0, 1, 2):
            continue
        if not all((a, b) in table or (b, a) in table for a, b in tri.edges(s)):
            continue
        graph = [set() for t in T]
        for a, b in E:
            if a in s and b in s:
                continue
            i, j = table[a, b], table[b, a]
            graph[i].add(j)
            graph[j].add(i)
        q = [
            table[a, b] for a, b in [(0, 1), (1, 2), (2, 0)] if a not in s or b not in s
        ]
        seen = set(q)
        for r in q:
            for t in graph[r]:
                if t not in seen:
                    q.append(t)
                    seen.add(t)
        omit = [t for i, t in enumerate(T) if i not in seen]
        if len(omit) <= 1:
            continue
        inner = set().union(*omit) - set(s)
        assert len(omit) == 2 * len(inner) + 1
        out.append((set(s), inner))
    return out


def predicate(seps, r):
    if any(r not in i | s for s, i in seps):
        return "excluded"
    m = [len(i) for s, i in seps if r in s]
    if not m:
        return "strict" if seps else "elementary"
    if len(m) != 1 or not m[0] % 2:
        return "excluded"
    return "corner" + str(m[0])


def inventory(b):
    counts = Counter()
    good = []
    for i, raw in enumerate(pieces(3, b)):
        T = [tuple(raw[k : k + 3]) for k in range(0, len(raw), 3)]
        S = separators(T)
        for r in range(3, b + 3):
            status = predicate(S, r)
            counts[status] += 1
            if status != "excluded":
                good.append((i, r, T, status))
    return counts, good


def mat(a):
    return nmod_mat(a.tolist(), P)


def inv(A):
    return np.asarray(mat(A).inv().tolist(), dtype=np.int64)


def wedge(A, B, i, j):
    return (A[np.ix_(i, i)] * B[np.ix_(j, j)] - A[np.ix_(i, j)] * B[np.ix_(j, i)]) % P


def expansion(K, L, R, gap, a, A, B):
    # Columns correspond to argument pairings in arbitrary pair order.
    # Rows correspond to row pairings in canonical order.
    p = P
    ones = A[-1][:, None] * B[-1][None, :]
    W = [ones]
    extra = [np.zeros_like(ones)]
    for i, j in zip(A[:-1], B[:-1]):
        k = K[np.ix_(i, j)]
        l = L[np.ix_(i, j)]
        r = R[np.ix_(i, j)]
        W.append(np.zeros_like(ones))
        extra.append(np.zeros_like(ones))
        for s in range(len(W) - 1, 0, -1):
            extra[s] = (extra[s] * k + extra[s - 1] * l + W[s - 1] * r) % p
            W[s] = (W[s] * k + W[s - 1] * l) % p
        W[0] = W[0] * k % p
        # No replacement at order zero

    def accum(T):
        return (
            sum(
                int(z.sum())
                * factorial(q + 1)
                * pow(2 * pow(gap, -1, p), q, p)
                * pow(prod(range(1, 2 * q, 2)), -1, p)
                for q, z in enumerate(T)
            )
            % p
        )

    b = 6 * a * accum(W) % p
    r = accum(extra)
    return b, r


def witness(i, root, T, h):
    p = P
    E = tri.diags(T)
    b = len(E) // 3
    n = b - 1
    w = np.array(
        [
            1
            + int.from_bytes(
                sha256(f"{b},{i},{root},{h},{k}".encode()).digest()[:4], "big"
            )
            % 99999
            for k in range(3 * b)
        ],
        dtype=np.int64,
    )
    C = np.zeros((b + 3, b), dtype=np.int64)
    order = [root] + [j for j in range(3, b + 3) if j != root]
    C[order] = np.eye(b, dtype=np.int64)
    a, d = np.array(E).T
    D = C[a] - C[d]
    T0 = D[:, 0] ** 2
    w = w * pow(int(w @ T0), -1, p) % p
    X = np.zeros((b + 3, 2), dtype=np.int64)
    X[1:3] = np.eye(2, dtype=np.int64)
    F = D.T @ (w[:, None] * D) % p
    L = -D.T @ (w[:, None] * (X[a] - X[d])) % p
    X[order] = inv(F) @ L % p
    H = np.vstack([D.T * (X[a, z] - X[d, z]) for z in (0, 1)] + [T0]) % p
    ker, rk = mat(H).nullspace()
    if rk != n:
        raise ZeroDivisionError()
    Z = np.array(ker.tolist(), dtype=np.int64)[:, :n].T
    basis, rank = mat(Z).rref()
    Z = np.asarray(basis.tolist(), dtype=np.int64)
    assert rank == n and not ((H @ Z.T) % p).any()
    dF = (D.T @ (Z[:, :, None] * D)) % p
    M = F[1:, 1:]
    pvec = -F[1:, 0] % p
    G = inv(M)
    H = G @ pvec % p
    gap = (1 - int(H @ pvec)) % p
    assert gap
    dM = dF[:, 1:, 1:]
    dp = -dF[:, 1:, 0] % p
    U = ((dp - dM @ H) % p).T
    # Build root star in positive cyclic order.
    succ = {
        f[(f.index(root) + 1) % 3]: f[(f.index(root) + 2) % 3] for f in T if root in f
    }
    cycle = [min(succ)]
    while succ[cycle[-1]] != cycle[0]:
        cycle.append(succ[cycle[-1]])
    ix = [E.index(tri.chord((k, root))) for k in cycle]
    Y = X[cycle] - X[root]
    cross = (
        np.triu(Y[:, 0, None] * Y[None, :, 1] - Y[:, 1, None] * Y[None, :, 0], 1) % p
    )
    v = cross @ w[ix] % p
    area = int(w[ix] @ v) % p
    da = Z[:, ix] @ ((v + cross.T @ w[ix]) % p) % p
    V = ((2 * area * dp - da[:, None] * pvec) % p * ((p + 1) // 2) % p).T
    (i, j), rows, cols = pairs(n)
    H = (dM[i] @ G % p) @ dM[j] % p
    K = (H[:, i, j] - H[:, j, i]).T % p
    W = wedge(U, U, i, j)
    R = (wedge(U, V, i, j) + wedge(V, U, i, j)) % p
    base, repl = expansion(K, W, R, gap, area, rows, cols)
    return base, repl, int(mat(U).rank())


def run(b):
    counts, good = inventory(b)
    rows = []
    checks = Counter()
    for i, r, T, status in good:
        for h in range(3):
            try:
                z = witness(i, r, T, h)
            except ZeroDivisionError:
                continue
            if (z[0] + z[1]) % P:
                break
        else:
            raise ValueError(i, r, status, T)
        m = int(status[-1]) if status.startswith("corner") else 0
        trivalent = sum(r in f for f in T) == 3
        assert h == 0 and bool(z[0]) == (m == 0)
        assert bool(z[1]) == (not trivalent)
        assert z[2] == b - 1 - m
        checks[status, h, bool(z[0]), bool(z[1]), z[2], trivalent] += 1
        rows.append([i, r, h, *z])
    return dict(
        size=b,
        counts=dict(sorted(counts.items())),
        checks=sorted(checks.items()),
        residues=sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps([run(b) for b in (3, 5, 7)], indent=2))

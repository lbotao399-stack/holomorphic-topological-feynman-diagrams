"""Independent exterior motions via Gale stresses and the pressure of a pinned flex."""

from hashlib import sha256
from itertools import permutations, combinations
import json
import numpy as np
from rooted_chains import coefficients, kernel, inv, P, mat
import tri


def next_disks(T, b):
    def canonical(U):
        neighbors = {e: sum(t) - sum(e) for t in U for e in tri.edges(t)}
        assert len(neighbors) == 3 * len(U)
        queue = [(0, 1)]
        names = {0: 0, 1: 1, 2: 2}
        seen = set()
        for i, j in queue:
            if (i, j) in seen or (i, j) not in neighbors:
                continue
            seen.add((i, j))
            k = neighbors[i, j]
            names.setdefault(k, len(names))
            queue.extend(((i, k), (k, j)))
        assert len(names) == b + 4
        return tri.key(tuple(names[v] for v in t) for t in U)

    for p in range(3, b + 3):
        new = b + 3
        w = {t[(t.index(p) + 1) % 3]: t[(t.index(p) + 2) % 3] for t in T if p in t}
        order = [min(w)]
        while len(order) < len(w):
            order.append(w[order[-1]])
        assert w[order[-1]] == order[0] and len(set(order)) == len(w)
        for i, j in combinations(range(len(order)), 2):
            if (j - i) in (1, len(w) - 1):
                continue
            arc = set(order[i:j])
            a, c = order[i], order[j]
            U = [(p, a, new), (p, new, c)]
            for t in T:
                if p in t and t[(t.index(p) + 1) % 3] in arc:
                    U.append(tuple(new if u == p else u for u in t))
                else:
                    U.append(t)
            yield canonical(U)


def trial(T, b, key):
    h = sha256(key.encode())

    def draw(n):
        h.update(b".")
        return np.array(
            [
                int.from_bytes(sha256(h.digest() + bytes([k])).digest()[:4], "big") % P
                for k in range(n)
            ],
            dtype=np.int64,
        )

    E = tri.diags(T)
    n = b + 3
    G = np.zeros((n, b - 1), np.int64)
    for l in range(n):
        I = [i for i in range(l) if l >= 3 and (i, l) not in E]
        R = kernel(G[I]) if I else np.eye(b - 1, dtype=np.int64)
        assert R.shape[1] == b - 1 - len(I) > 0
        G[l] = R @ draw(R.shape[1]) % P
    Z = kernel(G.T)
    assert Z.shape == (n, 4)
    assert all(mat(Z[list(I)]).det() for I in combinations(range(n), 4))
    H = Z @ draw(4) % P
    assert H.all()
    G = G * H[:, None] % P
    L = G @ G.T % P
    X = Z * np.array([pow(int(s), -1, P) for s in H], dtype=np.int64)[:, None] % P
    X = X @ inv(X[:4]) % P
    Q = X[:, 1:].copy()
    assert np.all(X.sum(axis=1) % P == 1) and not (L @ X % P).any()
    assert mat(L[3:, 3:]).rank() == b - 1
    i, j = np.array(E).T
    B = np.eye(n, dtype=np.int64)[3:]
    C = B[:, i] - B[:, j]
    assert np.array_equal((C * (-L[i, j])) @ C.T % P, L[3:, 3:])
    force = np.vstack([C * (Q[i, k] - Q[j, k]) for k in range(3)]) % P
    f = kernel(force.T)
    assert f.shape == (3 * b, 1)
    w = np.zeros((n, 3), np.int64)
    w[3:] = f.reshape(3, b).T
    assert not (((w[i] - w[j]) * (Q[i] - Q[j])).sum(axis=1) % P).any()

    def pressure(Q, L, w):
        F = L @ w % P
        return np.asarray(
            [F[u] @ (Q[u] - Q[v]) % P for u, v in permutations(range(3), 2)],
            dtype=np.int64,
        )

    c = pressure(Q, L, w)
    assert c.all()
    u = np.column_stack((w, -(Q * w).sum(axis=1) % P))
    q = np.column_stack((Q, np.ones(n, np.int64)))
    out = []
    for j in range(1, 7):
        R = np.eye(4, dtype=np.int64)
        R[:, 3] = [j - 1, j**3 - 1, 0, 1]
        A = q @ R % P
        d = A[:, 3]
        assert d.all()
        r = np.asarray([pow(int(z), -1, P) for z in d], dtype=np.int64)
        positions = A[:, :3] * r[:, None] % P
        stress = L * d[:, None] % P * d % P
        flex = u @ inv(R).T % P * r[:, None] % P
        v = pressure(positions, stress, flex[:, :3])
        assert np.array_equal(
            v,
            c * np.asarray([d[a] * r[b] % P for a, b in permutations(range(3), 2)]) % P,
        )
        out.append(v)
    det = int(mat(np.asarray(out)).det())
    assert det
    return [*map(int, c), det]


def main():
    E, J, _ = coefficients(32)
    T = [(2 * i + 1) * v for i, v in enumerate(E)]
    inc = [
        (3 * T[i] - J[i] + sum(T[j] * J[i - j] for j in range(1, i))) // 3
        for i in range(32)
    ]
    counts = []
    for i in range(2, 32, 2):
        splits = [(inc[i - j] - E[i - j]) * E[j] for j in range(1, i, 2)]
        counts.append([i, E[i], splits, E[i] + sum(splits)])
    assert [r[-1] for r in counts[:3]] == [1, 6, 97]
    octahedron = tri.key(
        [(0, 1, 3), (1, 2, 4), (2, 0, 5), (3, 1, 4), (4, 2, 5), (5, 0, 3), (3, 4, 5)]
    )
    levels = []
    disks = {octahedron}
    for b in range(3, 9):
        assert len(disks) == E[b]
        digest = sha256()
        checks = {}
        for r, T in enumerate(sorted(disks)):
            for a in range(20):
                try:
                    values = trial(T, b, f"{b},{r},{a}")
                except (AssertionError, ZeroDivisionError):
                    continue
                digest.update(
                    json.dumps([T, a, values], separators=(",", ":")).encode()
                )
                checks[a] = checks.get(a, 0) + 1
                break
            else:
                raise ValueError((b, r))
        levels.append([b, len(disks), checks, digest.hexdigest()])
        if b < 8:
            disks = {U for T in disks for U in next_disks(T, b)}
    print(json.dumps(dict(counts=counts, stresses=levels), indent=2))


if __name__ == "__main__":
    main()

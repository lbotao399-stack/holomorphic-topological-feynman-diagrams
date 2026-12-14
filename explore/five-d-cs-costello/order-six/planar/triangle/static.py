"""The signed Gaussian primitive, with one distinguished bounded face."""

from itertools import permutations
from functools import cache
from math import factorial
from collections import Counter
from hashlib import sha256
import json, numpy as np
from flint import nmod_mat
from tri import diags, tri, sign
from support import separators, sample


def structure(T):
    G = set(diags(T)) | {(0, 1), (0, 2), (1, 2)}
    n = (len(T) - 1) // 2
    inners = []
    for a, _ in separators(T):
        V = set(range(n + 3)) - set(a)
        W = V & {0, 1, 2}
        while True:
            U = {v for e in G if W & set(e) for v in e if v in V}
            if U <= W:
                break
            W |= U
        inners.append(V - W)
    marks = set(range(3, n + 3))
    for p in inners:
        marks &= p
    sizes = sorted(map(len, inners))
    shape = tuple(b - a for a, b in zip([0] + sizes, sizes + [n]))
    return shape, sorted(marks)


@cache
def involutions(d):
    def gen(r):
        if not r:
            yield [], []
            return
        a, *b = r
        for u, v in gen(b):
            yield [a] + u, v
        for i, c in enumerate(b):
            for u, v in gen(b[:i] + b[i + 1 :]):
                yield u, [(a, c)] + v

    # For each pairing of rows, sum over all assignments of the tangent columns.
    idx = np.array(list(permutations(range(d))))
    sig = [sign(x) for x in idx.tolist()]
    plans = []
    for u, v in gen(list(range(d))):
        perm = u + [j for pair in v for j in pair]
        # Ordered terms C_ij=dm_i J dm_j, paired with all column permutations.
        plans.append((u, v, sign(perm) * (-1) ** len(v)))
    return plans, idx.T, np.array(sig)


def state(T, t, p):
    E = diags(T)
    n = len(E) // 3
    J = np.vstack([np.zeros((3, n), dtype=int), np.eye(n, dtype=int)])
    i, j = np.array(E).T
    C = J[i] - J[j]
    X = np.eye(3 + n, 3, dtype=int)[:, 1:]
    M = C.T @ (C * t[:, None]) % p
    I = np.array(nmod_mat(M.tolist(), p).inv().tolist(), dtype=int)
    A = X[i] - X[j]
    Y = -I @ (C.T @ (A * t[:, None]) % p) % p
    H = np.vstack([C.T * col for col in (A + C @ Y).T]) % p
    H = H[:, :-1]
    mat = nmod_mat(H.tolist(), p)
    K, r = mat.nullspace()
    assert r == n - 1
    K = np.array(K.tolist(), dtype=int)[:, :r].T
    assert not (K @ H.T % p).any()
    K = np.column_stack((K, np.zeros(n - 1, dtype=int)))
    D = np.array([C.T @ (C * x[:, None]) for x in K]) % p
    B = D @ I % p
    return n, I, B, B[:, None] @ D[None, :] % p


def residue(st, m, p):
    n, I, B, Z = st
    j = m - 3
    assert I[j, j]
    var = pow(int(I[j, j]), -1, p)
    order = [i for i in range(n) if i != j]
    plan, P, sg = involutions(n - 1)
    val = 0
    for u, v, c in plan:
        t = sg.copy()
        for k, i in enumerate(u):
            t = t * B[P[k], order[i], j] % p
        for k, (i, l) in enumerate(v):
            a = len(u) + 2 * k
            t = t * Z[P[a], P[a + 1], order[i], order[l]] % p
        r = len(u)
        if n % 2:
            g = factorial(r) // (factorial(r // 2) * 2 ** (r // 2)) * pow(var, r // 2, p)
        else:
            g = 2 ** ((r + 1) // 2) * factorial((r - 1) // 2) * pow(var, (r + 1) // 2, p)
        val += c * g * int(t.sum())
    return (-1) ** j * val % p


def test(h):
    p = 1000003
    groups = Counter()
    hashed = sha256()
    disks = 0
    for i, T in enumerate(tri(h)):
        key, marks = structure(T)
        if not marks:
            continue
        disks += 1
        k = "".join(map(str, key))
        st = state(T, sample(h, i, 23), p)
        groups[k] += len(marks)
        for m in marks:
            d = residue(st, m, p)
            assert d, (i, m)
            hashed.update(f"{i},{m},{d}\n".encode())
    return dict(
        h=h,
        disks=disks,
        cases=sum(groups.values()),
        groups=dict(sorted(groups.items())),
        sha256=hashed.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps([test(h) for h in (2, 3, 4, 5, 6)], indent=2))

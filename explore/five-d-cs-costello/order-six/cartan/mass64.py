"""The two angular polynomials and exact integration-by-parts exchanges."""

from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations, product
import json
from math import comb, factorial, prod
from pathlib import Path
from struct import Struct
import sys
from tempfile import TemporaryDirectory

import numpy as np

import lift64

# variables m0,m1,m2;P_01,P_02,P_10,P_12,P_20,P_21;h01,h12,h02;d0,d1,d2
U = lift64.fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(15)))
X = U.gens()
P = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
H = [(0, 1), (1, 2), (0, 2)]
L = 2520
entry = Struct("<12Bq")
R = np.array([16**i for i in range(12)], dtype=np.int64)
rows = [(0, 3, 4), (1, 5, 6), (2, 7, 8)]
all_perms = [
    tuple(p)
    + tuple(3 + P.index((p[i], p[j])) for i, j in P)
    + tuple(9 + H.index(tuple(sorted((p[i], p[j])))) for i, j in H)
    for p in permutations(range(3))
]
factorials = np.array([factorial(i) for i in range(12)], dtype=np.int64)


@cache
def split(n):
    return [
        (a, b, n - a - b, comb(n, a) * comb(n - a, b))
        for a in range(n + 1)
        for b in range(n - a + 1)
    ]


def angle(W):
    out = [defaultdict(int), defaultdict(int)]
    for j, w in enumerate(W):
        D = out[int(j in (2, 3))]
        for x, t in w.terms():
            x = list(map(int, x))
            t = int(t)
            n = [x[3 * i + k] for i, k in P]
            if j == 1:
                n[2] += 1
            if j == 4:
                n[3] += 1
            phi = [x[3 * i + k] for i, k in P]
            if j == 1:
                phi[0] += 1
            if j == 4:
                phi[5] += 1
            if j == 2:
                phi[5] += 2
            if j == 3:
                phi[5] += 1
                phi[3] += 1
            for (a, b, c, v), (d, e, f, y), (g, h, i, z) in product(
                *map(split, x[::4][:3])
            ):
                s = [b, c, e, f, h, i]
                k = [m + n for m, n in zip(n, s)]
                r = [e, h, b, i, c, f]
                l0, l1, l2, l3, l4, l5 = [m + n for m, n in zip(phi, r)]
                wt = t * v * y * z
                for p, q in [(l0, l2), (l3, l5), (l1, l4)]:
                    a1 = (p + q + 1) * comb(p + q, p)
                    assert L % a1 == 0
                    wt *= L // a1
                D[tuple([a, d, g] + k + x[9:])] += wt
    return [U.from_dict(q) for q in out]


def chord_files(path):
    # The certified lift can be reconstructed using its first prime grid.
    old = json.loads((lift64.here / "lift64.json").read_text())
    W = lift64.proposal(path)
    assert [lift64.digest(w) for w in W] == [v["sha256"] for v in old["coefficients"]]
    files = [path / f"v{i}.bin" for i in range(2)]
    if all(x.exists() for x in files):
        prior = json.loads((lift64.here / "mass64.json").read_text())
        assert prior["sha256"] == [sha256(x.read_bytes()).hexdigest() for x in files]
        return files
    A = [X[i] + X[2 * i + 3] + X[2 * i + 4] for i in range(3)]
    args = list(X[:12]) + [A[i] + X[i + 9] + X[(i + 2) % 3 + 9] for i in range(3)]
    for i, f in enumerate(angle(W)):
        a = f.compose(*args)
        assert all(n < 8 for n in a.degrees()) and all(n == 0 for n in a.degrees()[12:])
        with files[i].open("wb") as out:
            for j in range(len(a)):
                e = tuple(map(int, a.monomial(j)[:12]))
                assert sum(e) == 15 - i
                out.write(entry.pack(*e, int(a.coefficient(j))))
        del a
    return files


def collect(a, c):
    i = np.argsort(a)
    b = a[i]
    idx = np.flatnonzero(np.append(True, b[1:] != b[:-1]))
    v = np.add.reduceat(c[i], idx)
    return b[idx][v != 0], v[v != 0]


def unpack(k):
    return np.column_stack([((k // r) % 16).astype(np.int16) for r in R])


def polynomial(files, j):
    out = []
    for k in range(j, 2):
        a = np.memmap(files[k], dtype=[("e", "12u1"), ("c", "<i8")], mode="r")
        e, c = a["e"], a["c"]
        assert max(abs(int(c.min())), abs(int(c.max()))) * len(c) < 2**62
        absolute = np.sum(np.abs(c))
        assert int(absolute) < 2**59
        for i in ([None] if k == j else [6, 8]):
            u = e if i is None else e + np.eye(12, dtype="u1")[i]
            b = np.full(len(u), 2**60, dtype=np.int64)
            for p in all_perms[: 2 if j else 6]:
                b = np.minimum(b, u @ R[list(p)])
            out.append(collect(b, c * (3 if i is not None else 1)))
    k, v = collect(*[np.concatenate(col) for col in zip(*out)])
    return unpack(k), v


def align(E, j):
    totals = E[:, :3] + E[:, 3:9].reshape(-1, 3, 2).sum(2)
    axes = np.column_stack((totals, np.zeros((len(E), 6), int), E[:, 9:]))
    assert axes.max() < 16
    G = np.full(len(E), 2**60, dtype=np.int64)
    a = np.zeros(len(E), dtype=np.int64)
    for p in all_perms[: 2 if j else 6]:
        g = axes @ R[list(p)]
        k = E @ R[list(p)]
        a = np.where(g == G, np.minimum(a, k), np.where(g < G, k, a))
        G = np.minimum(G, g)
    return unpack(a), G


def mult(E):
    assert E.min() >= 0 and E.max() < 12 and E.sum(1).max() <= 15
    return factorials[E].prod(axis=1)


def edges(A, c, j):
    M = R[all_perms[: 2 if j else 6],]
    mass = np.array([int(x) * int(y) for x, y in zip(c, mult(A))], dtype=object)
    keys = A @ R
    neg = {int(k): -x for k, x in zip(keys, mass) if x < 0}
    count = 0
    for b in np.flatnonzero(c > 0):
        x = A[b]
        acts = []
        for i, (u, v) in enumerate(H):
            if j and i == 1:
                continue

            def options(k):
                for f in rows[k]:
                    n = int(x[f])
                    if n == 0:
                        continue
                    r = Q(2 * n + 3, 2 * n) if j and f in (6, 8) else Q(1)
                    key = int(min(M @ x + M[:, 9 + i] - M[:, f]))
                    if neg.get(key, 0) > 0:
                        yield key, r

            for (a, r), (d, s) in product(options(u), options(v)):
                acts.append((min(neg[a] / r, neg[d] / s), a, d, r, s))
        for _, a, d, r, s in sorted(acts, reverse=True):
            t = (
                min(mass[b], neg[a] // r, neg[d] // s)
                if a != d
                else min(mass[b], neg[a] // (r + s))
            )
            if t > 0:
                mass[b] -= t
                if a == d:
                    neg[a] -= ceil(t * (r + s))
                else:
                    neg[a] -= ceil(t * r)
                    neg[d] -= ceil(t * s)
                count += 1
            if mass[b] == 0:
                break
    for k in np.flatnonzero(c < 0):
        mass[k] = -neg[int(keys[k])]
        assert mass[k] <= 0
    return mass, count


@cache
def cost(i, r, s):
    if i:
        return prod(Q(k * 2, 2 * k - 1) for k in range(r + 1, s + 1)) * prod(
            Q(2 * k + 3, 2 * k) for k in range(s + 1, r + 1)
        )
    if not r and s:
        return None
    return prod(Q(k * 2, 2 * k - 3) for k in range(r + 1, s + 1))


def ceil(v):
    return -(-v.numerator // v.denominator)


def supplies(A, G, mass, j):
    # Cheap ranks propose unordered matches. All charges use exact rational costs.
    trial = np.array(
        [
            [
                [
                    round(100000 * z) if (z := cost(i, r, s)) else 10**10
                    for s in range(8)
                ]
                for r in range(8)
            ]
            for i in range(2)
        ]
    )
    assert A[:, 3:9].max() < 8
    I = np.argsort(G, kind="stable")
    S = G[I]
    bounds = list(np.flatnonzero(np.append(True, S[1:] != S[:-1]))) + [len(I)]
    count = 0
    for f, t in zip(bounds, bounds[1:]):
        i = I[f:t]
        p = i[mass[i] > 0]
        n = i[mass[i] < 0]
        if not len(p):
            continue
        B = A[p, 3:9]
        D = A[n, 3:9]
        for idx in np.argsort(-10 * (B == 0).sum(1) + B.sum(1), kind="stable"):
            k = p[idx]
            rank = np.zeros(len(n), dtype=np.int64)
            for u in range(6):
                rank += trial[int(j and u in (3, 5)), B[idx, u], D[:, u]]
            for v in np.argsort(rank, kind="stable"):
                if rank[v] >= 10**10:
                    break
                h = n[v]
                if mass[h] == 0:
                    continue
                r = prod(
                    cost(int(j and u in (3, 5)), int(B[idx, u]), int(D[v, u]))
                    for u in range(6)
                )
                t = min(mass[k], (-mass[h]) // r)
                if t:
                    mass[k] -= t
                    mass[h] += ceil(t * r)
                    assert mass[h] <= 0
                    count += 1
                if mass[k] == 0:
                    break
    return count


def recover(path, j):
    f = path / f"exchanged{j}.txt"
    E, c = polynomial([path / "v0.bin", path / "v1.bin"], j)
    A, G = align(E, j)
    if f.exists():
        before = json.loads((lift64.here / "mass64.json").read_text())["tables"][j]
        assert sha256(f.read_bytes()).hexdigest() == before["after_sha256"]
        mass = np.array(list(map(int, f.read_text().splitlines())), dtype=object)
        return A, G, mass, before
    mass, first = edges(E, c, j)
    second = supplies(A, G, mass, j)
    f.write_text("".join(f"{x}\n" for x in mass))
    report = dict(
        terms=len(c),
        positive=int((c > 0).sum()),
        negative=int((c < 0).sum()),
        before_sha256=sha256(
            np.column_stack((E, c)).astype("<i8").tobytes()
        ).hexdigest(),
        moves=[first, second],
        after_sha256=sha256(f.read_bytes()).hexdigest(),
        positive_left=int((mass > 0).sum()),
        negative_left=int((mass < 0).sum()),
    )
    return A, G, mass, report


def main(path):
    files = chord_files(path)
    return dict(
        sha256=[sha256(f.read_bytes()).hexdigest() for f in files],
        counts=[f.stat().st_size // 20 for f in files],
        tables=[recover(path, j)[3] for j in range(2)],
    )


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                main(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()), indent=2
            )
        )

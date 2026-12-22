"""Character bounds and domain checks for the joint cyclic test."""

import os
import sys
from collections import Counter
from math import factorial, prod
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(wall / "old18"))
import counts as old
from shear8 import one, partitions, scalar

k = old.k
transport = old.transport


def kernel(n):
    m = Counter()
    for i in range(17, n + 1):
        for g in k.parts(n - i):
            m.update(
                transport.content((i, i) + tuple(j for v in g[::-1] for j in (v, v)))
            )
    return m


def add(m, a, vertical=False):
    t = Counter()
    for x, z in m.items():
        y = transport.transpose(x) if vertical else x
        for s in transport.strip(y, a):
            t[transport.transpose(s) if vertical else s] += z
    return t


S = {
    20: {s for s in partitions(20) if one(s) and not scalar(s)},
    21: {s for s in partitions(21) if scalar(s)} - {(21,), (20, 1), (19, 2)},
}
assert __debug__ and list(map(len, S.values())) == [57, 39]
outer = S[20] | S[21]
for n in (17, 18, 19):
    S[n] = {
        t
        for t in partitions(n)
        if any(len(s) >= len(t) and all(a <= b for a, b in zip(t, s)) for s in outer)
    }
S[20] -= {(16 - i, i, 1, 1, 1, 1) for i in range(4, 9)}
S[21] -= {(17, 2, 2), (16, 2, 2, 1), (16, 1, 1, 1, 1, 1)}
assert len(S[20]) == 52 and len(S[21]) == 36
K = {n: kernel(n) for n in range(17, 22)}
Z = Counter()
M = {17: Z, 18: Z, 19: add(K[17], 2)}
for n in (20, 21):
    M[n] = add(K[n - 2] - M[n - 2], 2) + add(K[n - 3], 3, True)
M[21].update(add(K[17], 4))
for _ in range(2):
    M[21].update(add(add(K[17], 2), 2))
    M[21].subtract(add(add(K[17], 3), 1))

prior = {}
for line in (here / "prior.txt").read_text().splitlines():
    name, r, *cols = line.split()
    assert name not in prior and len(cols) == int(r)
    prior[name] = int(r)
records = {}
for line in (here / "columns.txt").read_text().splitlines():
    name, *data = line.split()
    assert name not in records
    dim, extra, *weights = map(int, data[:13])
    nh, nm, ns = map(int, data[13:16])
    assert (
        dim in (6, 8)
        and 0 <= extra <= min(24, weights[0] + 2)
        and (not extra or (weights[0] and dim == 6))
    )
    assert len(data) == 16 + nh + nm + ns and min(nh, nm, ns) >= 0
    records[name] = (weights, nh, nm, ns)


def group(t, n):
    return k.char(lambda p: k.extra(t, p), n)


print("q types K KM k D P T R H W high mid supp")
for n in range(17, 22):
    P = k.char(k.coefficients, n)
    D = k.char(lambda p: sum(k.extra(t, p) for t in k.diag), n)
    C = group((5, 5, 5), n)
    high = [
        group(t, n) if n >= 20 else Z
        for t in ((18,), (15, 3), (13, 5), (12, 6), (11, 5, 2))
    ]
    W = group((12, 6, 1), n) if n >= 20 else Z
    T = group((8, 4, 4), n) if n >= 20 else Z
    R = group((7, 5, 5), n) if n >= 20 else Z
    results = []
    for t in sorted(S[n], reverse=True):
        name = k.label(t)
        a = K[n][t] - M[n][t]
        assert min(a, M[n][t], D[t] - P[t], T[t] - R[t]) >= 0
        if n < 20 and a:
            assert prior.pop(name) == a
        w = [b[t] for b in high]
        h = sum(w) - W[t]
        r = a + D[t] + T[t] - P[t] - R[t]
        assert h >= 0
        if not r + h:
            assert not any((a, T[t], D[t], *w)), name
            continue
        assert (
            len(t) <= 8 and prod(factorial(x) for x in transport.transpose(t)) <= 120960
        )
        weights, nh, nm, ns = records.pop(name)
        assert weights == [a, T[t], D[t], P[t], R[t], h, *w], (
            name,
            weights,
            [a, T[t], D[t], P[t], R[t], h, *w],
        )
        assert nh >= h and nm + ns == r and (not ns or not C[t]), (
            name,
            nh,
            nm,
            ns,
            r,
            C[t],
        )
        results.append(
            (K[n][t], M[n][t], a, D[t], P[t], T[t], R[t], sum(w), W[t], h, r, ns)
        )
    print(n, len(results), *map(sum, zip(*results)), flush=True)
assert not prior and not records

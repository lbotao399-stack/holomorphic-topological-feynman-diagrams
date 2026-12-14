"""Paired conformal divergences for historical cube 298."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import prod, factorial
from pathlib import Path
import gzip, json, sys

from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent / "wagner")]
from cube_lift import D, E, edge, path_bare

# Lexicographic powers on the seven completed position labels.
P = list(combinations(range(7), 2))
INDEX = [P.index(edge(i, j)) for i, j in D]
K = [[P.index(edge(i, j)) if i != j else -1 for j in range(7)] for i in range(7)]
TRIPLES = [[K[a][b] for a, b in combinations(S, 2)] for S in combinations(range(7), 3)]


def make(powers):
    t = [0] * 21
    for i, a in zip(INDEX, powers):
        t[i] = a
    for i in range(6):
        t[K[i][6]] = 16 - sum(t[k] for k in K[i][:6] if k >= 0)
    assert sum(t) == 56
    return tuple(t)


def valid(t):
    return max(t) < 8 and all(t[a] + t[b] + t[c] < 16 for a, b, c in TRIPLES)


def move(t, a, b, c, d):
    w = list(t)
    w[a] += 1
    w[b] += 1
    w[c] -= 1
    w[d] -= 1
    return tuple(w)


def step(t, H, pivot):
    """Return (shifted powers, signed cofactor, determinant) for one legal solve."""
    A = 6
    B = 2 if H == 4 else 0
    h = K[H][pivot]
    u = K[pivot][A]
    v = K[pivot][B]
    r = K[H][A]
    s = K[H][B]
    assert t[r] < 0 and t[s] == 0
    det = (1 - t[h]) * (t[u] + t[v] - t[h])
    if not det:
        return None
    w = move(t, v, r, u, s)
    if t[v] and not valid(w):
        return None
    out = []
    for infinity, I, J, z, c in [(A, u, v, t, t[v] + 1 - t[h]), (B, v, u, w, -t[v])]:
        if not c:
            continue
        for j, i in enumerate(K[pivot]):
            if j in [A, B, H, pivot] or not z[i]:
                continue
            out.append((move(z, i, K[H][infinity], I, K[H][j]), -c * z[i], det))
            out.append((move(z, i, K[H][infinity], h, K[infinity][j]), c * z[i], det))
        if z[J]:
            out.append((move(z, J, K[H][infinity], h, K[A][B]), c * z[J], det))
    for target, _, _ in out:
        assert target[s] == 0 and target[r] == t[r] + 1
        if not valid(target):
            return None
    return out


@lru_cache(180000)
def choose(t, H):
    if t[K[H][6]] == 0 or sum(t[k] > 0 for k in K[H] if k >= 0) <= 3:
        return -1
    B = 2 if H == 4 else 0
    for i in (9 - H, 1, 3, 2 - B):
        if t[K[i][H]] <= 1:
            continue
        row = step(t, H, i)
        if row is not None and all(choose(x, H) is not None for x, _, _ in row):
            return i
    return None


def source():
    obj, poly, raw = path_bare.stream(298)
    check = json.loads((HERE.parent / "cube_lift.json").read_bytes())
    assert raw == check["source"] and len(poly) == check["chains"]
    assert tuple(tuple(sorted(e)) for e in obj._core) == E
    for j in range(len(poly)):
        a = tuple(int(k) + 1 for k in poly.monomial(j))
        yield make(a), poly.coefficient(j) * prod(factorial(k - 1) for k in a)


def terms():
    with gzip.open("pivot.gz", "rt") as src:
        for line in src:
            a, b = line.split()
            yield tuple(map(int, a.split(","))), Q(b)


def run():
    cells = [Counter() for _ in range(8)]
    for t, w in source():
        assert valid(t)
        H = next(
            h
            for h in sorted([4, 5], key=lambda h: -t[K[h][6]])
            if choose(t, h) is not None
        )
        cells[-t[K[H][6]]][H, t] += w
    reduced = Counter()
    pivots = Counter()
    inputs = list(map(len, cells))
    for r in reversed(range(8)):
        for (H, t), w in cells[r].items():
            if not w:
                continue
            u = choose(t, H)
            if u == -1:
                B = 2 if H == 4 else 0
                order = (H, 9 - H, 6, B, 2 - B, 1, 3)
                reduced[tuple(t[K[order[i]][order[j]]] for i, j in P)] += w
            else:
                pivots[r, u] += 1
                for k, m, d in step(t, H, u):
                    cells[r - 1][H, k] += w * Q(m, d)
        cells[r].clear()
    choose.cache_clear()
    kinds = Counter()
    digest = sha256()
    with gzip.open("pivot.tmp", "wb", compresslevel=2) as dest:
        for t, c in sorted(reduced.items()):
            if not c:
                continue
            n = tuple(sum(t[k] > 0 for k in K[q] if k >= 0) for q in (0, 2))
            assert (
                t[1] <= 0
                and t[2] == 0
                and t[K[1][4]] == 0
                and t[K[1][2]] <= 0
                and valid(t)
            )
            kinds[n] += 1
            line = (",".join(map(str, t)) + " " + str(c) + "\n").encode()
            digest.update(line)
            dest.write(line)
    Path("pivot.tmp").replace("pivot.gz")
    return dict(
        initial=inputs,
        pivots=sorted([*k, v] for k, v in pivots.items()),
        terminal=sorted([*k, v] for k, v in kinds.items()),
        rows=sum(kinds.values()),
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))

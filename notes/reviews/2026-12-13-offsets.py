"""Reconstruct the pointwise insertion law directly over reduced disks."""

import sys, json
from random import Random
from functools import cache
from itertools import combinations, permutations, product
from collections import Counter
from hashlib import sha256
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix

P = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/planar/triangle"
sys.path.insert(0, str(P))
from tri import tri, orientation, diags


@cache
def disks(h):
    return [(t, diags(t), orientation(t)) for t in tri(h)]


def test(rec):
    rng = Random(rec["seed"])
    h = rec["h"]
    Y = [(Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(1))]
    for _ in range(h):
        v = rng.sample(range(11, 500), 3)
        Y.append((Q(v[0], sum(v)), Q(v[1], sum(v))))
    thresholds = {}
    adj = {i: set() for i in range(3, h + 3)}
    for a, b in rec["graph"]:
        for i, j in ((a + 3, b + 3), (b + 3, a + 3)):
            adj[i].add(j)
            thresholds[i, j] = Q(rng.randint(1, 800), 30000)
    boundary = (0, 1, 2)
    labels = tuple(adj)
    pos = set()
    for i, j, k in permutations(range(3 + h), 3):
        x, y = Y[i]
        u, v = Y[j]
        a, b = Y[k]
        d = (u - x) * (b - y) - (v - y) * (a - x)
        assert d
        if d > 0:
            pos.add((i, j, k))

    @cache
    def induced(corners, L):
        """For each embedding solve the 3d by 3d square systems in all offsets at once."""
        if not L:
            return [(1, [], [], [])]
        d = len(L)
        result = []
        orders = [corners + p for p in permutations(L)]
        for faces, E, sign in disks(d):
            for V in orders:
                if not all((V[i], V[j], V[k]) in pos for i, j, k in faces):
                    continue
                emit = [(V[i], V[j], V[k]) for i, j, k in faces]
                edges = [(V[i], V[j]) for i, j in E]
                idx = {frozenset(e): i for i, e in enumerate(edges)}
                if not all(frozenset((i, j)) in idx for i in L for j in adj[i]):
                    continue
                order = V[3:]
                means = [
                    [(int(i == a) - int(i == b)) * (Y[a][j] - Y[b][j]) for a, b in edges]
                    for j, i in product((0, 1), order)
                ]
                tight = {
                    (i, j): [
                        int(set((a, b)) == {i, j}) - thresholds[i, j] * int(i in (a, b))
                        for a, b in edges
                    ]
                    for i in order
                    for j in adj[i]
                }
                for choice in product(*(sorted(adj[i]) for i in order)):
                    sel = list(zip(order, choice))
                    rows = [tight[e] for e in sel] + means
                    A = Matrix(rows)
                    det = A.det()
                    assert det
                    rhs = Matrix(
                        [[thresholds[i, j] * int(k == i) for k in labels] for i, j in sel]
                        + [[0] * h for _ in means]
                    )
                    U = A.solve(rhs)
                    inequalities = U.tolist()
                    for i, j in tight.keys() - set(sel):
                        r = (Matrix([tight[i, j]]) * U).tolist()[0]
                        r[i - 3] -= thresholds[i, j]
                        inequalities.append(r)
                    result.append((sign * (1 if det > 0 else -1), emit, edges, inequalities))
        return result

    @cache
    def insertions(corners, L):
        ans = [0, 0]
        for w, _, _, rows in induced(corners, L):
            if all(sum(row) > 0 for row in rows):
                ans[0] += w
                ans[1] += 1
        return ans

    @cache
    def terms(A):
        remaining = set(labels) - set(A)
        data = []
        for w, faces, edges, rows in induced(boundary, A):
            s, n = w, 1
            for i, j, k in faces:
                B = tuple(
                    sorted(
                        v
                        for v in remaining
                        if (i, j, v) in pos and (j, k, v) in pos and (k, i, v) in pos
                    )
                )
                if not B:
                    continue
                if not all(adj[v].issubset(B) for v in B):
                    n = 0
                    break
                p, q = insertions((i, j, k), B)
                s *= p
                n *= q
            if n:
                data.append((s, n, rows))
        return data

    sets = [
        A
        for size in range(2, h + 1, 2)
        for A in combinations(labels, size)
        if all(adj[i].issubset(A) for i in A)
    ]
    digest = sha256()
    sizes = Counter()
    patterns = [tuple((mask >> j) & 1 for j in range(h)) for mask in range(1, 2**h)]
    patterns.append(tuple(range(2, h + 2)))
    for number, D in enumerate(patterns):
        hist = Counter()
        total = 0
        for A in sets:
            if any(b and j not in A for j, b in enumerate(D, 3)):
                continue
            for s, n, rows in terms(A):
                if all(sum(x * b for x, b in zip(row, D)) > 0 for row in rows):
                    total += s
                    hist[str(len(A))] += n
        assert total == rec["signed"], (D, total)
        sizes.update(hist)
        if sum(D) == 1:
            assert hist == rec["roots"][D.index(1)]
        if number >= 2**h - 2:
            assert hist == rec["roots"][h + number - (2**h - 2)]
        digest.update(f"{D} {total} {sorted(hist.items())}\n".encode())
    return dict(
        h=h,
        labels=rec["graph"],
        seed=rec["seed"],
        checks=len(patterns),
        degree=rec["signed"],
        active_totals=dict(sorted(sizes.items())),
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps([test(r) for r in json.loads((P / "offsets.json").read_text())], indent=2))

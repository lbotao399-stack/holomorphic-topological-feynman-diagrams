"""Direct grounded determinant, all cotrees, exact largest-root isolation."""

from pathlib import Path
from itertools import combinations
from collections import defaultdict
from math import comb
from flint import fmpz_mat as Z
import json

order = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"
graphs = json.loads((order / "census/graphs_10.json").read_text())
ids = {
    i
    for i, _, _ in map(
        json.loads, (order / "paired-extra/smaller.jsonl").read_text().splitlines()
    )
    if i not in (59, 286, 383)
}
scale = 10**8
slots = range(9)


def roots(p, m):
    # Coefficients of f((m+h)/scale), in ascending degree in h, scaled by scale^6.
    return [
        sum(comb(i, j) * p[i] * scale ** (6 - i) * m ** (i - j) for i in range(j, 7))
        for j in range(7)
    ]


def top(p):
    l = 0
    r = 55 * scale
    while l + 1 < r:
        m = (l + r) // 2
        if min(roots(p, m)) <= 0:
            l = m
        else:
            r = m
    assert all(x > 0 for x in roots(p, r))
    return l


def witness(M, p, E, x):
    # Entries are polynomials in descending order. Take a column of adj(tI-M).
    M = [list(map(int, r)) for r in M.tolist()]
    for k in slots:
        v = [int(i == k) for i in slots]
        coords = [v + [0]]
        for j in range(8):
            v = [sum(u * z for u, z in zip(row, v)) for row in M]
            if j < 6:
                v[k] += p[5 - j]
            coords.append(v + [0])
        signs = []
        for a, b in E:
            lo = hi = 0
            for i, row in enumerate(coords):
                lo, hi = min(lo * x, lo * (x + 1)), max(hi * x, hi * (x + 1))
                c = (row[a] - row[b]) * scale**i
                lo += c
                hi += c
            if lo <= 0 <= hi:
                break
            signs.append("+" if lo > 0 else "-")
        if len(signs) == len(E):
            return k, "".join(signs)
    raise ArithmeticError("widen precision")


def check(E):
    D = [[int(a == i) - int(b == i) for i in slots] for a, b in E]

    def matrix(B):
        N = Z([r for i, r in enumerate(D) if i not in B])
        det = N.det()
        if not det:
            return
        assert abs(det) == 1
        H = Z([D[i] for i in B])
        return (N.transpose() * N).inv(integer=True) * (H.transpose() * H)

    classes = defaultdict(list)
    ordinal = 0
    for B in combinations(range(15), 6):
        M = matrix(B)
        if M is None:
            continue
        v = list(map(int, M.charpoly().coeffs()))
        assert v[:3] == [0] * 3 and len(v) == 10
        classes[tuple(v[3:])].append((ordinal, B))
        ordinal += 1
    heights = {p: top(p) for p in classes}
    x = max(heights.values())
    winners = [p for p in classes if heights[p] == x]
    assert len(winners) == 1
    p = winners[0]
    assert roots(p, x)[0] < 0 and min(roots(p, x)[1:]) > 0
    best = {str(i): witness(matrix(B), p, E, x) for i, B in classes[p]}
    return dict(
        trees=ordinal, polynomials=len(classes), floor=x, ascending=p, attaining=best
    )


if __name__ == "__main__":
    reps = {}
    for i in sorted(ids):
        reps.setdefault(graphs[i]["core"], [(p[0], p[-1]) for p in graphs[i]["chains"]])
    ans = {g: check(edges) for g, edges in reps.items()}
    assert len({v["floor"] for v in ans.values()}) == len(ans) == 25
    print(json.dumps(dict(scale=scale, cores=ans), indent=2))

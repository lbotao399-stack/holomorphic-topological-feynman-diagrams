"""Exact area bounds for paired assignments. Compile sweep.cpp first."""

import bipolar as b
import tempfile
from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
import sys
import subprocess, json
from functools import lru_cache


@lru_cache(None)
def tab(g, i, j):
    ed = b.split(g, i, j)
    return [
        (sum(int(s == x) << h for h, ((s, _), x) in enumerate(zip(ed, row[1]))), row)
        for row in b.table(g, i, j)
    ]


def assignments(g, ap, bp):
    i, j = ap
    k, l = bp
    s, t = i[0], j[0]

    def edge(p):
        return p[0] + int(p > i) + int(p > j)

    v, u = edge(k), edge(l)
    indexed = b.split(g, s, t)
    rows = tab(g, s, t)
    yield str(len(rows))
    for code, (count, x, y, r) in rows:
        if v == u:
            sign = 1 if x[v] == indexed[v][0] else -1
        elif r[y[v]] >> x[u] & 1:
            sign = 1
        elif r[y[u]] >> x[v] & 1:
            sign = -1
        else:
            sign = 0

        # Duplicate the old direction at each suppressed vertex.
        # First restore the later mark, even when the two shared an edge.
        def pad(n, v):
            return (n & ((1 << v) - 1)) | ((n >> v & 1) << v) | (n >> v << (v + 1))

        yield f"{pad(pad(code,u),v)} {count} {sign}"


def gen(i, g, w):
    pos = [
        (a, d, p[d + 1] - 10)
        for a, p in enumerate(g["chains"])
        for d in range(len(p) - 2)
    ]
    p, q = [tuple(p for p, k in zip(pos, w) if k // 2 == c) for c in (0, 1)]
    edges = [x for path in g["chains"] for e in zip(path, path[1:]) for x in e]
    yield f"{i} " + " ".join(map(str, edges))
    yield from assignments(g["core"], p, q)
    yield from assignments(g["core"], q, p)


def cells(binary, p):
    with tempfile.TemporaryFile("w+t") as output:
        with subprocess.Popen(
            [binary], stdin=subprocess.PIPE, stdout=output, text=True
        ) as proc:
            for i, (graph, w, _) in enumerate(p):
                proc.stdin.write("\n".join(gen(i, b.sc.GRAPHS[graph], w)) + "\n")
        assert proc.returncode == 0
        output.seek(0)
        for row in output:
            yield list(map(int, row.split()))


def optimize(h, T, F):
    # Exact primal and dual witnesses in the order 0,3,5,6,2,4.
    if h == 4:
        moves = ["-9/10", "1/5", "-38/35", "-1756/35"]
        values = [
            "16501/9798",
            "-10489/9840",
            "777/2167",
            "373/8078",
            "-563/644",
            "-3004/9835",
            "183/3401",
        ]
    else:
        moves = ["-31/1008", "1/84", "113/1176", "-8581/588"]
        values = ["0"]
    shift = list(map(Q, moves))
    rays = Counter()
    radius = Q()
    fixed = [Q() for _ in range(4)]
    for row, width in T.items():
        r = row[h] + sum(x * c for x, c in zip(shift, row))
        radius += width * abs(r)
        if r:
            fixed = [f + u * width * (1 if r > 0 else -1) for f, u in zip(fixed, row)]
        elif any(row[:4]):
            a, c = b.prim(list(map(Q, row[:4])))
            rays[a] += width * c
    keys = sorted(rays)
    matrix = b.Matrix(keys).T
    piv = list(matrix.rref()[1])
    inv = matrix[:, piv].inv()
    free = [j for j in range(len(keys)) if j not in piv]
    assert len(values) == len(free)
    widths = [rays[k] for k in keys]
    pivsol = inv * (-b.Matrix(fixed) - matrix[:, free] * b.Matrix(list(map(Q, values))))
    # Check independent allowed intervals on the four corrected pivots.
    interval = b.enclosure()
    constraints = [b.bound(row, interval) for row in F[:4]]
    slacks = [widths[i] - abs(Q(x)) for i, x in zip(free, values)]
    for j, (i, x) in enumerate(zip(piv, pivsol)):
        low, high = b.bound(list(map(Q, inv[j, :])), constraints)
        slacks.append(widths[i] - abs(Q(x)) - max(abs(low), abs(high)))
    assert min(slacks) > Q(1, 1000)
    center = [
        f + sum(x * c for x, c in zip(shift, col)) for f, col in zip(F[h], zip(*F[:4]))
    ]
    low, high = b.bound(center, interval)
    return dict(
        shift=moves,
        center=list(map(str, center)),
        radius=str(radius),
        active=[[list(a), str(rays[a])] for a in keys],
        piv=piv,
        dual_free=values,
        dual_basic=list(map(str, pivsol)),
        slack_floor_milli=min(slacks) * 1000 // 1,
        limits_milli=[(low - radius) * 1000 // 1, -((-(high + radius)) * 1000 // 1)],
    )


def evaluate(rows, p, F):
    T = Counter()
    digest = sha256()
    totals = Counter()
    for idx, ((i, w, x), (j, lo, full, part, rej, rec)) in enumerate(
        zip(p, rows, strict=True)
    ):
        assert idx == j and 0 <= rej <= 10**6 * part
        R, S = b.dual(b.sc.GRAPHS[i], w)
        assert (
            sum(R) * sum(S) == lo + full + part + rec
            and rec == R[1] * S[2] + R[2] * S[1]
        )
        totals.update(
            dict(
                product=lo + full + part + rec,
                reciprocity=rec,
                nonpositive=lo,
                excluded=full,
                moment_cells=part,
                moment_excluded_millionths=rej,
                improved=int(full + rej > 0),
            )
        )
        digest.update(
            (
                json.dumps([i, w, lo, full, part, rej, rec], separators=(",", ":"))
                + "\n"
            ).encode()
        )
        row, c = b.prim(x)
        T[row] += c * Q((lo + part) * 10**6 - rej, 720**2 * 10**6)
    l, h = Q(-1, 696), Q(1, 829)
    T[0, 0, 0, 1, 0, 0] += (h - l) / 2
    F[3][0] -= (h + l) / 2
    return dict(
        rows=len(p),
        counts=totals,
        digest=digest.hexdigest(),
        constant_rows=[list(map(str, row)) for row in F],
        answers={str(2 * h - 6): optimize(h, T, F) for h in (4, 5)},
    )


if __name__ == "__main__":
    p, F = b.terms()
    print(json.dumps(evaluate(cells(sys.argv[1], p), p, F), indent=2))

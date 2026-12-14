"""Checks for five integrated lengths on triangle-containing six-loop cores."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp
from tripod import laplacian

here = Path(__file__).resolve().parent


def identities():
    u, t, B, C = sp.symbols("u t B C", positive=True)
    H = 1 + (B + C) * t**2
    G = (B + C) * u**2 - B**2
    x = t**2 * G / H
    A = (u**2 - B * (1 + C * t**2)) / H
    D = (B + C) * A + B * C
    a = A * x / u**2
    b = B * x / u**2
    c = C + A * B / u**2
    f = sp.Matrix([x, A]).jacobian([t, u]).det()
    rules = [
        x + A + B - u**2,
        t**2 * D - x,
        D - G / H,
        f - 4 * t * u * G / H**2,
        c - (1 + C * t**2) * G / (H * u**2),
        a * b + a * c + b * c - x * D / u**2,
        a + b - (u**2 + B**2 * t**2) * x / (H * u**2),
        b + c - G / u**2,
        a + c - G * ((1 + C * t**2) ** 2 + u**2 * t**2) / (H * u) ** 2,
        a * u / (t * D) - A * t / u,
        b * u / (t * D) - B * t / u,
        c * u / (t * D) - (1 + C * t**2) / (u * t),
    ]
    A0 = sp.Symbol("A0", positive=True)
    w2 = A0 + B + ((B + C) * A0 + B * C) * t**2
    v2 = B * (1 + C * t**2)
    rules += [w2 - v2 - A0 * H, (A0 + B) * C - ((B + C) * A0 + B * C) + A0 * B]
    s, r, h, dr, dh = sp.symbols("s r h dr dh")
    # Check the differentiated two-letter formula before integrating in s.
    L = sp.log(1 - s / h)
    rhs = (
        -(dr * L / (s - r)).diff(s)
        + (dr - dh) / (r - h) * (1 / (s - r) - 1 / (s - h))
        - dh / (h * (s - r))
    )
    rules += [
        (L / (s - r)).diff(r) * dr + (L / (s - r)).diff(h) * dh - rhs,
        (L / s).diff(h) + 1 / (h * (s - h)),
        sp.diff(-(L + s / h) / s + L / h, s) - (L + s / h) / s**2,
    ]
    for v in rules:
        assert sp.cancel(v) == 0
    return len(rules)


def reduced(E, T, tri):
    # e: apex, i and j opposite endpoints. h: lead carrying the fifth length.
    e, i, j = tri
    edges = [tuple(x) for x in E]
    labels = [
        next(
            (k, a + b - v)
            for k, (a, b) in enumerate(edges)
            if v in (a, b) and a + b - v not in tri
        )
        for v in (i, j, e)
    ]
    assert len(set(r for _, r in labels)) == 3
    v1, v2, v3 = [r for _, r in labels]
    remain = [k for k, (a, b) in enumerate(edges) if a not in tri and b not in tri]
    vs = [v for v in range(10) if v not in tri and v != v3] + [v3]
    assert len(remain) == 9
    for drop in (v1, v2, v3):
        seen = {min(set(vs) - {drop})}
        for _ in vs:
            for k in remain:
                a, b = edges[k]
                if drop not in (a, b) and (a in seen or b in seen):
                    seen.update((a, b))
        assert len(seen) == 6
    M, V = laplacian([edges[k] for k in remain], [T[k] for k in remain], vs)
    U = M.inv()
    r, s = vs.index(v1), vs.index(v2)
    A0 = U[r, r] - U[r, s]
    B = U[s, s] - U[r, s] + T[labels[1][0]]
    C = U[r, s]
    assert min(A0, B, C) > 0

    def edge(a, b):
        return edges.index((min(a, b), max(a, b)))

    # Incident lead goes to the third terminal and is in the tripod.
    pts = [edge(e, i), edge(e, j), labels[2][0], edge(i, j), labels[0][0]]
    for values in product([1, 2], repeat=5):
        t = T[:]
        for n, v in zip(pts, values):
            t[n] = v
        m, n, l, x, y = values
        A = A0 + y
        d = x + A + B
        a = A * x / d
        b = B * x / d
        c = C + A * B / d
        D = (B + C) * A + B * C
        assert d * (a * b + a * c + b * c) == x * D
        f, g, h = m + a, n + b, l + c
        assert laplacian(edges, t, range(10))[1] == V * d * (f * g + g * h + h * f)
    return [*tri, *pts, str(V), str(A0), str(B), str(C)]


def main(path):
    cores = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    ranks = json.loads((here / "core.json").read_text())["ranks"]
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "star.json").read_text())["outputs_sha256"]
    )
    counts = Counter(
        q[1] for q in map(json.loads, raw.splitlines()) if isinstance(q, list)
    )
    rows = {}
    digest = sha256()
    for id in sorted(map(int, ranks)):
        E = cores[id]["edges"]
        triples = [
            tri
            for tri in combinations(range(10), 3)
            if all([a, b] in E for a, b in combinations(tri, 2))
        ]
        if not triples:
            continue
        controls = [
            reduced(E, list(range(1, 16)), perm)
            for tri in triples
            for perm in permutations(tri)
        ]
        digest.update(
            (json.dumps([id, controls], separators=(",", ":")) + "\n").encode()
        )
        rows[id] = dict(
            placements=counts[id],
            rank=ranks[str(id)]["rank"],
            triples=triples,
            first=controls[0],
        )
    cases = sum(6 * len(q["triples"]) for q in rows.values())
    return dict(
        identities=identities(),
        cores=rows,
        placements=sum(q["placements"] for q in rows.values()),
        ranks=sum(q["rank"] for q in rows.values()),
        orders=cases,
        determinants=32 * cases,
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))

"""Acyclic six-point reductions for the unaligned prism. All powers are doubled."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
# Vertices 1,2,A,B,X,Y in that order.
EDGES = (
    tuple(combinations(range(4), 2)) + tuple((u, k) for k in (4, 5) for u in range(4)) + ((4, 5),)
)
EDGE = {(u, v): j for j, e in enumerate(EDGES) for u, v in (e, e[::-1])}
TRIPLES = [tuple(EDGE[e] for e in combinations(s, 2)) for s in combinations(range(6), 3)]
ROUTE = HERE / "route.txt"


def complete(v):
    a, b, c, d, e, f, g, h, i = v
    assert sum(v) == 52
    t = [d, a, f, c, b, 0, g, h, i, e]
    for k in range(5):
        t.append(26 - sum(j for p, j in zip(EDGES, t) if k in p))
    return tuple(t)


def check(p):
    assert len(p) == 15 and p[5] == 0 and max(p) < 13
    assert all(sum(v for edge, v in zip(EDGES, p) if i in edge) == 26 for i in range(6))
    assert all(p[a] + p[b] + p[c] < 26 for a, b, c in TRIPLES)
    assert {i for i, t in enumerate(p) if t % 2} == {1, 4, 10, 11, 12, 13}
    assert all(t >= 0 or t % 2 for t in p)


def identity(base, x, y, j):
    assert len({x, y, j}) == 3 and {x, y, j} <= set(range(6))
    e = EDGE
    terms = Counter({base: base[e[x, j]] - base[e[x, y]]})
    for i in range(6):
        if i in (x, y, j):
            continue
        c = base[e[x, i]]
        if not c:
            continue
        for a, b, sign in ((j, y, 1), (y, j, -1)):
            row = list(base)
            row[e[x, i]] += 2
            row[e[y, j]] += 2
            row[e[x, a]] -= 2
            row[e[i, b]] -= 2
            terms[tuple(row)] += sign * c
    return {u: w for u, w in terms.items() if w}


def boundary(p):
    if not all(p[i] for i in (2, 3, 8, 9)):
        return "star", p
    if not p[14]:
        return "m0", p
    if not p[0]:
        return "d0", p
    if not p[6]:
        return "mixed", p
    if not p[7]:
        # Exchange both triangles: 1 with 2 and A with B.
        r = (1, 0, 3, 2, 4, 5)
        q = tuple(p[EDGE[r[u], r[v]]] for u, v in EDGES)
        return "mixed", q
    return None, p


def read_routes():
    # Encode one coefficient at a time by its doubled edge powers plus 5.
    for line in ROUTE.read_text().splitlines():
        assert len(line) == 33
        a = tuple(int(c, 18) - 5 for c in line[:30])
        yield a[:15], a[15:], *map(int, line[30:])


def targets():
    return json.loads((HERE.parent / "six-core/two.json").read_bytes())["286"]["rows"]


def audit():
    resolved = {}
    leaves = {k: set() for k in ("star", "d0", "m0", "mixed")}
    length = Counter()
    for p, b, x, y, j in read_routes():
        assert p not in resolved and not boundary(p)[0]
        check(b)
        # In the potential zero-coefficient case the unshifted basis must
        # still be locally integrable. Verify every differentiated term too.
        terms = identity(b, x, y, j)
        assert terms.pop(p)
        check(p)
        depth = 0
        length[len(terms)] += 1
        for u in terms:
            check(u)
            name, q = boundary(u)
            if name:
                leaves[name].add(q)
            else:
                depth = max(depth, resolved[q])
        resolved[p] = depth + 1
    requested = {complete(v) for v, *_ in targets()}
    assert len(requested) == 640 and requested <= set(resolved)
    return leaves, dict(
        targets=len(requested),
        steps=len(resolved),
        depth=max(resolved.values()),
        fanout=dict(sorted(length.items())),
        route_sha256=sha256(ROUTE.read_bytes()).hexdigest(),
        leaves={name: len(s) for name, s in leaves.items()},
    )


if __name__ == "__main__":
    print(json.dumps(audit()[1], indent=2))

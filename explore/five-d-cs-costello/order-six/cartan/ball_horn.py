"""Choose an angular recursion separately on all the shifted Cartan graphs."""

from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path
import json, sys
import soft

here = Path(__file__).resolve().parent


def bits(mask):
    while mask:
        v = mask & -mask
        yield v.bit_length() - 1
        mask ^= v


def plan(n, E):
    full = (1 << n) - 1
    adj = [0] * n
    for i, j in E:
        assert i != j and not adj[i] >> j & 1
        adj[i] |= 1 << j
        adj[j] |= 1 << i

    def components(mask):
        while mask:
            s = mask & -mask
            done = 0
            while s != done:
                new = s ^ done
                done = s
                for i in bits(new):
                    s |= adj[i] & mask
            yield s
            mask ^= s

    @cache
    def best(s):
        if s.bit_count() == 1:
            return (0, 0, 1, next(bits(s)))
        e = sum((adj[i] & s).bit_count() for i in bits(s)) // 2
        alt = []
        for i in bits(s):
            a = b = d = 0
            for c in components(s ^ (1 << i)):
                cost, odd, depth, _ = best(c)
                a += cost
                b += odd
                d = max(d, depth)
            alt.append((a + e, b + e - s.bit_count() + 1, d + 1, i))
        return min(alt)

    def choice(g):
        a = b = d = 0
        for s in components(full ^ (1 << g)):
            c, k, h, _ = best(s)
            a += c
            b += k
            d = max(d, h)
        # Both halves of an edge may supply a radial index, except
        # at the ground and unit-radius vertex.
        radial = (
            2 * len(E)
            - adj[g].bit_count()
            - min(adj[j].bit_count() for j in range(n) if j != g)
        )
        return (a + radial, b, d, g, a)

    count, parity, depth, g, angular = min(map(choice, range(n)))
    parent = [-1] * n
    ancestors = [0] * n

    def grow(mask, prev, path):
        for component in components(mask):
            root = best(component)[-1]
            parent[root] = prev
            ancestors[root] = path | 1 << root
            grow(component ^ (1 << root), root, ancestors[root])

    grow(full ^ (1 << g), g, 0)
    # Check the edge supports and the binary moment constraints by
    # inserting a column for every angular summation variable.
    piv = {}
    m = 0
    for i, j in E:
        if g in (i, j):
            continue
        shared = ancestors[i] & ancestors[j]
        assert shared in (ancestors[i], ancestors[j]) and shared
        for k in bits(shared):
            r = (1 << (i * n + k)) | (1 << (j * n + k))
            m += 1
            while r:
                p = r.bit_length()
                if p not in piv:
                    piv[p] = r
                    break
                r ^= piv[p]
    assert m == angular and m - len(piv) == parity
    assert max(x.bit_count() for x in ancestors) == depth
    best.cache_clear()
    return count, parity, depth, g, angular, parent


def run(file):
    data = file.read_bytes()
    shift = json.loads((here / "shift.json").read_bytes())
    assert sha256(data).hexdigest() == shift["outputs_sha256"]
    graphs = soft.load("graphs_10")
    cores = {x["core"]: [(c[0], c[-1]) for c in x["chains"]] for x in graphs}
    rows, profiles = [], Counter()
    for line in data.splitlines():
        j, g, m, D, W = json.loads(line)
        _, E = soft.census.expanded_graph(cores[g], [1 + k for k in m], 10)
        assert sorted(Counter(i for e in E for i in e).values()) == [2] * 3 + [3] * 10
        n, p, d, root, a, tree = plan(13, E)
        rows.append([j, n, p, d, root, a, tree])
        profiles[n, p, d] += 1
        if len(rows) % 100 == 0:
            print(j, flush=True, file=sys.stderr)
    assert len(rows) == 1293
    return dict(
        total=len(rows),
        counts=sorted(Counter(n for _, n, *_ in rows).items()),
        horn_sums=sum(12 * 2**p for _, _, p, *_ in rows),
        profiles=[[*k, v] for k, v in sorted(profiles.items())],
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), separators=(",", ":")))

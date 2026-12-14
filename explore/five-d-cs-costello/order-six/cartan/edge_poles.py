"""Cut and denominator certificates for separately inserted six-loop monomials."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import lcm
from pathlib import Path
import sys, json
import numpy as np
import soft

here = Path(__file__).resolve().parent


def denominators():
    c = [(i, j, k) for i, j, k in product(range(6), repeat=3) if i + j + k <= 8]
    return [
        lcm(*((i + 1) * (j + 1) * (k + 1) for i, j, k in c)),
        lcm(*((i + j + 2) * (j + 1) * (k + 1) for i, j, k in c if i + j <= 5)),
    ]


def velocity(rows):
    # Consecutive jumps are the three signed basis momenta up to orientation.
    controls = {}
    counts = Counter()
    for j, g, m, d, W in rows:
        assert len(m) == 15 and len(W) == 3 and sum(m) == 3 and max(m) <= 2
        for k, w in enumerate(W):
            pairs = iter(zip(w[::2], w[1::2]))
            momenta = iter([(1, 0), (0, 1), (-1, -1)])
            trial = []
            for e, h in enumerate(m):
                x, y = next(pairs)
                for i in range(h):
                    a, b = next(momenta)
                    u, v = next(pairs)
                    assert a * (v - y) == b * (u - x)
                    x, y = u, v
                # Reduce the last segment instead of the first.
                if h == 1:
                    if a:
                        y -= a * b * x
                        x = 0
                    else:
                        y = 0
                elif h == 2:
                    x = y = 0
                if x or y:
                    counts[k, h] += 1
                    trial.append([e, x, y])
            assert list(pairs) == [] and list(momenta) == []
            if k == 2 and trial:
                controls[str(j)] = [g, d, trial]
    assert controls == json.loads((here / "velocity.json").read_text())["leading"]
    return [[counts[i, j] for j in range(3)] for i in range(3)]


def ranks(edges):
    # r(S)=|S| plus the graphic rank of its complement minus nine.
    out = []
    for S in range(1 << 15):
        comp = [1 << i for i in range(10)]
        k = 0
        for i, (a, b) in enumerate(edges):
            if S >> i & 1 or comp[a] == comp[b]:
                continue
            k += 1
            z = comp[a] | comp[b]
            for j in range(10):
                if z >> j & 1:
                    comp[j] = z
        out.append(S.bit_count() + k - 9)
    assert out[0] == 0 and out[-1] == 6
    return np.array(out, dtype=np.int16)


def inspect(edges, placements, B):
    rank = ranks(edges)
    tau = int(np.count_nonzero((B.sum(axis=1) == 6) & (rank == 6)))
    r = rank[1:-1]
    g = 6 - r[::-1]
    N = len(r)
    s = B[1:-1].sum(axis=1, dtype=np.int16)
    # At each subset count placements with p marks on those edges.
    m = np.zeros((6, N), dtype=np.int64)
    for marks in placements:
        i, j, k = [i for i, v in enumerate(marks) for _ in range(v)]
        p = B[1:-1, i] + B[1:-1, j] + B[1:-1, k]
        for d in range(4):
            m[d] += p == d
    assert np.all(m.sum(axis=0) == len(placements))
    cuts = Counter()
    exceptions = []
    for d in range(5):
        # d=p+1_{insertion in S}, over all fifteen insertion choices.
        w = m[d] * (15 - s) + m[d - 1] * s
        k = np.maximum(g, s - 1 + d - 2 * r)
        bound = np.minimum(4 * s, 5 * r - 1 - ((k + 1) // 2))
        gap = 15 * r - 2 * (bound + d + s)
        assert np.all(gap[w > 0] > 0)
        bad = np.flatnonzero(gap <= 0)
        if len(bad):
            assert d == 4
            exceptions.extend((int(s[t]), int(r[t])) for t in bad)
        for h in np.unique(gap[w > 0]):
            cuts[int(h)] += int(w[gap == h].sum())
    assert sum(cuts.values()) == 15 * len(placements) * N
    assert set(exceptions) <= {(1, 1), (3, 2), (9, 4)}
    return dict(
        placements=len(placements),
        trees=tau,
        checks=sum(cuts.values()),
        minimum=min(cuts),
        at_minimum=cuts[min(cuts)],
        exceptions_at_four=[
            sum(x == (a, b) for x in exceptions) for a, b in [(1, 1), (3, 2), (9, 4)]
        ],
    )


def main(path):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    rows = [z for line in raw.splitlines() if isinstance(z := json.loads(line), list)]
    cores = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    groups = defaultdict(list)
    for j, g, m, d, W in rows:
        groups[g].append(m)
    assert len(groups) == 14 and len(rows) == 1143
    v = velocity(rows)
    B = ((np.arange(1 << 15)[:, None] >> np.arange(15)) & 1).astype(np.int16)
    c = {g: inspect(cores[g], m, B) for g, m in sorted(groups.items())}
    tau = max(item["trees"] for item in c.values())
    common = denominators()
    limit = max(common) * (tau * 5**6) ** 5 * tau * 15 * 12**6
    return dict(
        moment_denominators=common,
        velocity_counts=v,
        checks=sum(row["checks"] for row in c.values()),
        cores=c,
        grid_bound=limit,
        grid_bits=limit.bit_length(),
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))

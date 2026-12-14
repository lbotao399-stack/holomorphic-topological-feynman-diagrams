"""An absolute sector estimate for all shifted rank coefficients."""

from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory
from math import factorial
from hashlib import sha256
import sys, json, subprocess
import networkx as nx
import fold, soft, velocity

here = Path(__file__).resolve().parent
PI = Q(314159265358979323846, 10**20)


def read(name):
    return json.loads((here / (name + ".json")).read_text())


def edge_orbits(E):
    ix = {tuple(sorted(e)): i for i, e in enumerate(E)}
    assert len(ix) == len(E)
    G = nx.Graph(E)
    return sorted(
        tuple(ix[tuple(sorted((p[i], p[j])))] for i, j in E)
        for p in nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter()
    )


def groups(path):
    six = {
        r["core"]: tuple((v[0], v[-1]) for v in r["chains"])
        for r in soft.load("graphs_10")
    }
    records = [
        v
        for line in path.read_bytes().splitlines()
        if isinstance(v := json.loads(line), dict)
    ]
    five, sources = fold.marked_groups(records)
    out = {}

    def add(h, g, m, d, w):
        key = h, g
        if key not in out:
            E = (five if h == 5 else six)[g]
            out[key] = (E, edge_orbits(E), {})
        E, autos, entries = out[key]
        assert len(m) == len(E) and sum(m) == h - 2 and max(m) <= 2
        assert d is None or m[d] == 1
        masks = min(
            (
                sum(1 << p[i] for i, v in enumerate(m) if v),
                sum(1 << p[i] for i, v in enumerate(m) if v == 2),
                0 if d is None else 1 << p[d],
            )
            for p in autos
        )
        entry = entries.setdefault(masks, [0, Q(0), Q(0)])
        entry[0] += 1
        for i, v in enumerate(w):
            entry[i + 1] += v

    n5 = n6 = 0
    for g, rows in sources.items():
        for row, mp, _, perm, e, _ in rows:
            n5 += 1
            d = perm[e]
            _, _, labels, _, _ = fold.fractions5.paths(row, five[g], mp)
            p = soft.mom[labels[d]]
            (term,) = row["terms"]
            w = []
            for x, y, z in term["vectors"][:2]:
                assert soft.bracket(x, p) == soft.bracket(y, p)
                w.append(
                    abs(
                        Q(
                            soft.bracket([3 * u + v for u, v in zip(x, z)], p),
                            16 * term["signed_denominator"],
                        )
                    )
                )
            add(5, g, [int(i in labels) for i in range(12)], d, w)
    for j, g, m, D, _, _, _, Z in velocity.stream(path):
        n6 += 1
        k = 0
        for i, b in enumerate(m):
            w = []
            for v in Z[:2]:
                x, y = v[2 * k : 2 * k + 2]
                assert v[2 * k : 2 * (k + b + 1)] == [x, y] * (1 + b)
                w.append(
                    Q(max(abs(x), abs(y), abs(x - y)), abs(D) * (2 if 2 in m else 1))
                )
            k += 1 + b
            if not any(w):
                continue
            assert b < 2
            a = list(m)
            a[i] += 1
            add(6, g, a, None, w)
    assert (n5, n6) == (149, 1143)
    return out


@cache
def cap(h, n):
    if n == 0:
        return Q(0)
    p = h // 2
    # exp(1/128) > its Taylor partial sum
    a = Q(1, 128)
    lo = sum(a**i / factorial(i) for i in range(4))
    l = 0
    r = 4096
    while l + 1 < r:
        m = (l + r) // 2
        if lo**m >= n * 2**p:
            r = m
        else:
            l = m
    assert r < 4096
    return sum((a * r) ** i / factorial(i) for i in range(3 * h - 3)) / 2**p


def ceil(x):
    return -(-x.numerator // x.denominator)


def run(path):
    groups_data = groups(path)
    payload = []
    for (h, g), (E, autos, entries) in groups_data.items():
        assert h in (5, 6)
        payload.append(f"{h} {len(entries)}")
        payload.extend(f"{a} {b}" for a, b in E)
        payload.extend(" ".join(map(str, m)) for m in entries)
    with TemporaryDirectory() as d:
        exe = Path(d) / "cap"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(here / "cotree_cap.cpp"), "-o", str(exe)],
            check=True,
        )
        data = subprocess.check_output(
            [exe], input="\n".join(payload) + "\n", text=True
        )
    rows = iter(data.splitlines())
    records = []
    totals = [Q(0), Q(0)]
    for (h, g), (E, autos, entries) in groups_data.items():
        agg = [Q(0), Q(0)]
        gap = 100
        hi = 0
        lines = []
        for m, (count, w1, w2) in entries.items():
            line = next(rows)
            lines.append(line)
            n, b, _, top, cost = map(int, line.split())
            gap = min(gap, b)
            hi = max(hi, top)
            const = Q(15, 8) if h == 6 else Q(3)
            for i, w in enumerate((w1, w2)):
                agg[i] += w * cost * cap(h, top) * const / (2**64 * 6 * PI ** (h - 3))
        for i in range(2):
            totals[i] += agg[i]
        records.append(
            dict(
                h=h,
                g=g,
                terms=sum(v[0] for v in entries.values()),
                types=len(entries),
                trees=n,
                min_gap=gap,
                max_count=hi,
                bounds=list(map(ceil, agg)),
                digest=sha256(("\n".join(lines) + "\n").encode()).hexdigest(),
            )
        )
    assert next(rows, None) is None
    finite = read("star")["finite"]
    bounds = []
    for t, row in zip(totals, finite):
        bounds.append(ceil(t + sum(abs(Q(k)) * 10**i for i, k in enumerate(row))))
    top = Q(read("mesh_bounds")["sixth20"][1], 10**20)
    assert top < 0

    from itertools import count

    paired = read("../paired-extra/sweep")["answers"]
    intervals = [
        list(map(lambda n: Q(n, 1000), paired[d]["limits_milli"])) for d in ("2", "4")
    ]
    step = lambda a, b: next(n for n in count(1) if top * n**4 + b * n**2 + a < 0)
    # Use bisection on the much larger absolute bound.
    l = 0
    r = 1

    def neg(n):
        return top * n**4 + bounds[1] * n**2 + bounds[0] < 0

    while not neg(r):
        r *= 2
    while l + 1 < r:
        m = (l + r) // 2
        if neg(m):
            r = m
        else:
            l = m
    a, b = [v[1] for v in intervals]
    n = step(a, b)
    margin = top * n**4 + b * n**2 + a
    return dict(
        cores=records, bounds=bounds, absolute_rank=r, rank=n, margin=str(margin)
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))

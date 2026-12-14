"""Reduce every folded velocity before cubature, then compare the full sample streams."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product, permutations
from pathlib import Path
from unittest.mock import patch
import json
import sys

from flint import fmpq as Q, nmod_mat
import sympy as sy

import soft, core, fold

here = Path(__file__).resolve().parent
P = 1000000009
root = 263655498
assert sy.isprime(P) and root * root % P == 15


def short():
    s = sy.sqrt(15)
    R = sy.Rational
    line = [(R(1, 2), R(4, 9))] + [((5 + t) / 10, R(5, 18)) for t in [s, -s]]
    tri = [(R(2, 3), R(1, 3), R(9, 80))]
    for t in [s, -s]:
        x = (6 + t) / 21
        tri.extend(
            [
                (1 - a, c, (155 + t) / 2400)
                for a, b, c in sorted(set(permutations([1 - 2 * x, x, x])), key=str)
            ]
        )
    assert len(tri) == 7
    for k in range(6):
        assert sy.expand(sum(w * x**k for x, w in line)) == R(1, k + 1)
        for j in range(6 - k):
            assert sy.expand(sum(w * x**k * y**j for x, y, w in tri)) == R(
                1, (j + 1) * (k + j + 2)
            )

    def red(t):
        v = sy.expand(t).subs(s, root)
        return Q(int(v.p) * pow(int(v.q), -1, P) % P)

    box = [(x, y, z, a * b * c) for (x, a), (y, b), (z, c) in product(line, repeat=3)]
    pair = [(x, y, z, a * b) for (x, y, a), (z, b) in product(tri, line)]
    return [[tuple(map(red, row)) for row in g] for g in [box, pair]]


def reduce(m, flow, w):
    k = 0
    out = []
    for n in m:
        x, y = w[2 * k : 2 * k + 2]
        jumps = []
        for h in range(k, k + n):
            a, b = (f[h + 1] - f[h] for f in flow)
            v, r = (w[2 * h + 2 + i] - w[2 * h + i] for i in range(2))
            assert (a or b) and a * r == b * v
            jumps.append((a, b))
        if n == 1:
            a, b = jumps[0]
            if a:
                assert abs(a) == 1
                x, y = 0, y - b * a * x
            else:
                y = 0
        if n == 2:
            (a, b), (c, d) = jumps
            assert abs(a * d - b * c) == 1
            x = y = 0
        out.extend([x, y] * (n + 1))
        k += n + 1
    assert len(out) == 36
    return out


def stream(path):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    G = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    for line in raw.splitlines():
        r = json.loads(line)
        if isinstance(r, dict):
            continue
        j, g, m, D, W = r
        _, edges = soft.census.expanded_graph(G[g], [1 + k for k in m], 10)
        _, C, f = soft.frame(edges)
        Z = [reduce(m, f, w) for w in W]
        yield j, g, m, D, W, C, f, Z


def run(rows):
    fast = short()
    slow = [core.nodes()[0], fold.ordered()]
    inputs = []
    for t, grids in enumerate([slow, fast]):
        box, pair = grids
        data = []
        for grid in (box, pair, [(z, x, y, w) for x, y, z, w in pair]):
            data.append(
                [str(len(grid))]
                + [
                    " ".join(
                        str(int(q.numerator) * pow(int(q.denominator), -1, P) % P)
                        for q in r
                    )
                    for r in grid
                ]
            )
        for j, g, m, D, W, C, f, Z in rows:
            k = 0 if max(m) == 1 else 1 if m.index(2) < m.index(1) else 2
            values = [g, j, D, *m] + sum(C + f + (Z if t else W), [])
            assert max(map(abs, values)) < P
            data[k].append(" ".join(map(str, values)))
        inputs.extend(["\n".join(d) + "\n" for d in data])
    # Change only the field constant in the temporary translation unit.
    read = Path.read_text

    def field(path, *args, **kwargs):
        source = read(path, *args, **kwargs)
        if path.name == "values.cpp":
            assert source.count("constexpr int prime = 1000000007;") == 1
            return source.replace(
                "constexpr int prime = 1000000007;", f"constexpr int prime = {P};"
            )
        return source

    with patch.object(Path, "read_text", field):
        result = fold.compile_run(inputs)
    assert result[:3] == result[3:]
    ranks = defaultdict(lambda: [0] * 9)
    terms = {r[0] for r in rows}
    for text in result[:3]:
        for line in text.splitlines():
            g, j, *z = map(int, line.split())
            assert len(z) == 9
            terms.remove(j)
            ranks[g] = [(a + b) % P for a, b in zip(ranks[g], z)]
    assert not terms
    controls = {}
    for g, v in sorted(ranks.items()):
        values = [v[i : i + 3] for i in range(0, 9, 3)]
        rank = nmod_mat(values, P).rank()
        assert rank == 2 + int(g in [51, 53, 56, 59, 64])
        controls[g] = dict(rank=rank, top=[r[-1] for r in values])
    return dict(
        field=P,
        short=[len(v) for v in fast],
        original=[len(v) for v in slow],
        digest=sha256("".join(result[:3]).encode()).hexdigest(),
        controls=controls,
    )


def main(path):
    rows = list(stream(path))
    assert len(rows) == 1143
    support = Counter()
    top = {}
    reduced = []
    for j, g, m, D, W, C, f, Z in rows:
        reduced.append((j, Z))
        u = Z[-1]
        assert bool(any(u)) == bool(any(W[-1]))
        if not any(u):
            continue
        k = 0
        p = []
        for i, n in enumerate(m):
            a, b = u[2 * k : 2 * k + 2]
            if a or b:
                p.append([i, a, b])
                support[n] += 1
            k += n + 1
        top[j] = [g, D, p]
    return dict(
        rows=len(rows),
        velocity_sha256=sha256(json.dumps(reduced).encode()).hexdigest(),
        supported=dict(support),
        leading=top,
        check=run(rows),
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))

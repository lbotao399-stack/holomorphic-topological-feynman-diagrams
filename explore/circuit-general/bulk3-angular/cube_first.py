"""Bulk3 graph 298, all 48 first readings via a paired shift on the cube."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip, json
from hashlib import sha256
from itertools import combinations
from math import factorial, prod
from pathlib import Path

import networkx as nx
from flint import fmpq_mpoly_ctx

from cube_lift import E, D, edge
from direct import CurrentRelations, ROWS
from minor import SparseEngine
from routes import trees

HERE = Path(__file__).resolve().parent
TREE = (0, 1, 2, 3, 4, 5, 9, 10, 12, 13, 14)
PAIRS = tuple(edge(*p) for p in D) + ((0, 5), (2, 4))
INC = [[j for j, p in enumerate(PAIRS) if i in p] for i in range(6)]
CUTS = [
    (8 * (k - 1), tuple(i for i, e in enumerate(PAIRS) if set(e) <= set(S)))
    for k in range(2, 6)
    for S in combinations(range(6), k)
]
GAMMA = [0] + [factorial(k) for k in range(9)]


def compress():
    row = ROWS[298]
    obj = SparseEngine(row, tree=TREE, max_terms=2000000)
    assert tuple(tuple(sorted(e)) for e in obj._core) == E
    chains = tuple(tuple(x.edges) for x in obj._chains)
    assert chains[8] == (8, 12) and chains[10] == (11,) and chains[11] == (13, 15, 14)
    sums = defaultdict(lambda: [0] * 5)
    for powers, c in obj._bare.terms():
        v = tuple(int(x) + 1 for x in powers)
        a = tuple(sum(v[k] for k in seq) for seq in chains)
        b = int(c) * prod(GAMMA[k] for k in v)
        assert sum(a) == 40 and a[11] == 7
        data = sums[a]
        for j, n in enumerate((1, 16 - 2 * v[11] - v[14] - v[12], v[12], v[15], v[14])):
            data[j] += b * n
    assert (
        len(obj._bare)
        == json.loads((HERE / "cube_lift.json").read_text())["source"]["terms"]
    )
    # Reflect vertices 2,4 in 3,5 respectively.
    perm = (0, 2, 1, 4, 3, 7, 8, 5, 6, 10, 9, 11)
    assert all(sums[tuple(a[i] for i in perm)][4] == v[4] for a, v in sums.items())
    return sums


def polynomial():
    ctx = fmpq_mpoly_ctx.get(tuple(f"t{i}" for i in range(12)))
    t = ctx.gens()
    forest = trees(E)
    U = ctx.from_dict({tuple(int(i not in T) for i in range(12)): 1 for T in forest})

    def reading(k, u, v):
        ans = {}
        for T in forest:
            if k not in T:
                continue
            G = nx.Graph([E[i] for i in T if i != k])
            G.add_node(E[k][0])
            A = nx.node_connected_component(G, E[k][0])
            sgn = int(u in A) - int(v in A)
            if sgn:
                ans[tuple(int(i not in T) for i in range(12))] = sgn
        return ctx.from_dict(ans)

    d = U.derivative
    assert reading(10, 5, 7) == U - t[10] * d(10)
    assert 2 * reading(10, 3, 5) == t[8] * (d(4) - d(10) - d(8))
    assert 2 * reading(10, 7, 6) == t[11] * (d(9) - d(10) - d(11))
    return reading(0, 6, 7)


def check(a):
    assert len(a) == 14 and sum(a) == 40 and min(a[:12]) >= 0 and min(a[12:]) >= -1
    assert all(a[k] > 0 for k in INC[4] if k < 12)
    assert all(sum(a[k] for k in INC[i]) >= 16 for i in (4, 5))
    assert all(sum(a[i] for i in v) < cap for cap, v in CUTS)


def reduce(sums, transfer, archive):
    out = Counter()
    nine = sha256()
    n9 = critical = boundary = simple = direct = 0

    def emit(tag, a, w):
        line = (json.dumps([tag, a, w], separators=(",", ":")) + "\n").encode()
        if archive is not None:
            archive.write(line)
        return line

    for a0, (bare, low, c, z, _) in sorted(sums.items()):
        a = a0 + (0, 0)
        check(a)
        if bare:
            direct += 1
        if z:
            nine.update(emit("D", a0, z))
            n9 += 1
        out[a] += 7 * low
        if not c:
            continue

        def shift(pos, neg, w):
            k = list(a)
            for j in pos:
                k[j] += 1
            for j in neg:
                k[j] -= 1
            ke = tuple(k)
            check(ke)
            out[ke] += w

        p = 16 - sum(a[i] for i in INC[3])
        if p == 7:
            critical += 1
            for dropped in (4, 10):
                shifted = list(a)
                shifted[8] += 1
                shifted[dropped] -= 1
                for cap, indices in CUTS:
                    gap = cap - sum(shifted[i] for i in indices)
                    assert gap > 0 or (
                        gap == 0
                        and cap == 32
                        and set(indices) == set(range(14)) - set(INC[3])
                    )
            out[a] += c * (a[10] - a[4])
            for i in (0, 4):
                h = PAIRS.index(edge(3, i))
                shift((8, h), (10, PAIRS.index(edge(2, i))), c * a[h])
                shift((8, h), (4, PAIRS.index(edge(5, i))), -c * a[h])
        else:
            assert p < 7
            simple += 1
            boundary += int(a[4] == 1) + int(a[10] == 1)
            shift((8,), (4,), 7 * c)
            shift((8,), (10,), -7 * c)
    digest = sha256()
    freq = Counter()
    for a, w in sorted(out.items()):
        if w:
            digest.update(emit("F", a, w))
            freq[a[12:]] += 1
    tr = []
    for x, v in transfer.terms():
        k = tuple(map(int, x))
        assert sum(k) == 5 and all(
            sum(k[i] for i in INC[j] if i < 12) >= 2 for j in (4, 5)
        )
        tr.append([list(k), int(v)])
    for k, v in sorted(tr):
        nine.update(emit("T", k, v))
    return dict(
        index=298,
        compressed=len(sums),
        bare=direct,
        critical=critical,
        simple=simple,
        boundary=boundary,
        slot34=dict(
            denominator=112 * GAMMA[8],
            sha256=digest.hexdigest(),
            classes=sorted([list(k), v] for k, v in freq.items()),
            rows=sum(freq.values()),
        ),
        exterior=dict(
            denominator=7 * GAMMA[9], sha256=nine.hexdigest(), left=n9, right=len(tr)
        ),
    )


def main():
    p = ArgumentParser()
    p.add_argument("--archive", type=Path)
    args = p.parse_args()
    sums = compress()
    transfer = polynomial()
    if args.archive:
        with gzip.open(args.archive, "wb", compresslevel=2) as arc:
            rec = reduce(sums, transfer, arc)
    else:
        rec = reduce(sums, transfer, None)
    R = CurrentRelations(ROWS[298])
    assert R.free == [34, 38, 47]
    F = Fraction
    prime = {34: {"F": F(1)}, 38: {"D": F(1, 2), "K": F(-5, 16)}, 47: {"K": F(3, 8)}}
    vals = R.reconstruct({"K": F(1)}, prime)
    R.check({"K": F(1)}, vals)
    assert vals[0][2] == {"D": F(1)}
    rec.update(
        rank=R.rank,
        equations=len(R.rows),
        tensor=[[[str(z.get(k, F(0))) for k in "KFD"] for z in row] for row in vals],
    )
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()

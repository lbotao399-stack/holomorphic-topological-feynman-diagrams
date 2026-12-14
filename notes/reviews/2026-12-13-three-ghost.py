"""Independent ribbon, polynomial and prism controls for the three-ghost term."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from math import prod, factorial
from functools import cache
from flint import fmpq_mat as M, fmpz_mat as Z, fmpq as Q, fmpz_mpoly_ctx
import networkx as nx
import json, sys

BASE = Path(__file__).resolve().parents[2] / "explore"
RECORD = BASE / "taxonomy/10d-order-four/lower/three/check.json"
PERIOD = BASE / "circuit-general/assembly/tables/prism_q9.json"


def check_degree(p, w):
    a = [0, *range(2, 2 + p), 1]
    b = [0, *range(2 + p, 5), 1]
    core = list(zip(a, a[1:])) + list(zip(b, b[1:])) + [(0, 1), (2, 5), (3, 5), (4, 5)]
    masses = [1 + c for c in w] + [1] * 3
    for mask in range(1, 64):
        inside = [j for j, (a, b) in enumerate(core) if mask >> a & 1 and mask >> b & 1]
        h = len(inside) - mask.bit_count() + 1
        if h and h > 0 and sum(masses[j] for j in inside) <= 5 * h:
            return
    return core


@cache
def candidate_data():
    counts = Counter()
    out = []
    for p in range(4):
        for w in product(range(5), repeat=6):
            if sum(w) != 12:
                continue
            b = sum(w[p + 1 : 5])
            if b > 1:
                continue
            core = check_degree(p, w)
            if not core:
                continue
            C, _, _ = flow(core, 5, None)
            for singleton in ([-1] if b else range(w[-1])):
                counts[p] += 1
                L = [j for j in range(p, -1, -1) for _ in range(w[j])] + [5] * (
                    w[-1] - 1 + b
                )
                R = [j for j in range(p + 1, 5) for _ in range(w[j])] + [5] * (1 - b)
                for r in range(11):
                    out.append(((p, w, singleton, r), L[r:] + L[:r] + R, C, core))
    return counts, out


def flow(edges, n, rhs):
    # Fundamental cycles of the last spanning tree by descending edge numbers.
    B = Z([[int(u == j) - int(v == j) for j in range(n)] for u, v in edges])
    ids = list(range(n + 1))
    t = []
    e = []
    for j in reversed(range(len(edges))):
        a, b = edges[j]
        if ids[a] == ids[b]:
            e.append(j)
        else:
            t.append(j)
            ids = [ids[a] if h == ids[b] else h for h in ids]
    B0 = Z([B.tolist()[j] for j in t])
    H = Z([B.tolist()[j] for j in e]) * B0.inv()
    J = t + e
    C = Z(
        [
            [
                int(-H[i, J.index(j)]) if j in t else int(e[i] == j)
                for j in range(len(edges))
            ]
            for i in range(4)
        ]
    )
    if Z(B.transpose().tolist() + C.tolist()).det() < 0:
        for j in range(len(edges)):
            C[0, j] = -C[0, j]
    assert not any((C * B).entries())
    if rhs is None:
        return C, None, None
    Y = B0.transpose().inv() * Z(rhs)
    flows = Z(
        [
            [int(x) for x in Y.tolist()[t.index(j)]] if j in t else [0] * 5
            for j in range(len(edges))
        ]
    )
    assert B.transpose() * flows == Z(rhs)
    return C, flows, B


def graph(shape, wave):
    p, w, s, r = shape
    core = check_degree(p, w)
    edges = []
    labels = []
    groups = []
    tag = 5
    forward = set(range(2, 2 + p))
    for i, (a, b) in enumerate(core):
        marks = list(range(tag, tag + (w[i] if i < 6 else 0)))
        labels.append(marks)
        tag += len(marks)
        if p < i < 5:
            forward.update(marks)
        if i == 5:
            forward.update(j for k, j in enumerate(marks) if k != s)
        path = [a] + marks + [b if i < 6 else 17]
        groups.append(list(range(len(edges), len(edges) + len(path) - 1)))
        edges.extend(zip(path, path[1:]))
    d = list(range(2, 2 + p)) + list(range(2 + p, 5))[::-1]
    z = sum(labels[: p + 1], [])[::-1] + [j for j in labels[5] if j in forward]
    y = sum(labels[p + 1 : 5], []) + [j for j in labels[5] if j not in forward]
    out = z[r:] + z[:r] + y
    assert len(out) == 12 and len(z) == 11
    # Cyclic successor of each half-edge. A pair uses consecutive integers.
    triples = []
    for v in range(17):
        incoming = [2 * j + 1 for j, (a, b) in enumerate(edges[:18]) if v == b]
        outgoing = [2 * j for j, (a, b) in enumerate(edges[:18]) if v == a]
        if v < 2:
            triples.append(
                (outgoing[0], outgoing[2], outgoing[1]) if v == 0 else tuple(incoming)
            )
        else:
            mark = 36 + v
            triples.append(
                (incoming[0], mark, outgoing[0])
                if v in forward
                else (incoming[0], outgoing[0], mark)
            )
    nxt = {a: b for g in triples for a, b in zip(g, g[1:] + g[:1])}
    for face in (out[:11], out[11:], d):
        v = 36 + face[0]
        read = []
        for _ in range(51):
            if v >= 36:
                read.append(v - 36)
            v = nxt[v ^ 1 if v < 36 else v]
            if v == 36 + face[0]:
                break
        assert read == face
    signs = []
    for k in range(3):
        source = list(sum(triples, ()))
        count = 0
        # Left derivatives remove heads before tails, then input marks.
        for j in range(18):
            for v in (2 * j + 1, 2 * j):
                count += source.index(v)
                source.remove(v)
        for j in d[k:] + d[:k]:
            count += source.index(36 + j)
            source.remove(36 + j)
        for j in out:
            count += source.index(36 + j)
            source.remove(36 + j)
        # The three head/tail contractions at the spoke labels supply
        # -1 each, then three left derivatives act in reverse order.
        signs.append((-1) ** (count + 3 + 3))
    assert len(set(signs)) == 1
    rhs = [[0] * 5 for _ in range(17)]
    for x, a in zip(out, wave):
        rhs[x][a] = 1
    return signs[0], edges, groups, rhs


def det(rows, ctx):
    # Divide only after taking each 2-by-2 minor exactly.
    sign = 1
    last = ctx.constant(1)
    while len(rows) > 1:
        i, j = min(
            ((i, j) for i, row in enumerate(rows) for j, z in enumerate(row) if z),
            key=lambda u: len(rows[u[0]][u[1]]),
            default=(None, None),
        )
        if i is None:
            return ctx.constant(0)
        if i:
            rows[i], rows[0] = rows[0], rows[i]
            sign = -sign
        if j:
            for row in rows:
                row[j], row[0] = row[0], row[j]
            sign = -sign
        u = rows[0]
        rows = [
            [(x * u[0] - y * row[0]) // last for x, y in zip(row[1:], u[1:])]
            for row in rows[1:]
        ]
        last = u[0]
    return sign * rows[0][0]


def signedpoly(edges, groups, rhs):
    C, Y, B = flow(edges, 17, rhs)
    buckets = []
    chains = []
    for chain in groups:
        chains.append([])
        for n, e in enumerate(chain):
            if not n or any(rhs[edges[e][0]][2:]):
                chains[-1].append(len(buckets))
                buckets.append([])
            buckets[-1].append(e)
    assert len(buckets) == 13
    ctx = fmpz_mpoly_ctx.get(tuple(f"q{i}" for i in range(13)))
    # Split each group's time in increasing ratio 1:2:3:...
    t = [None] * 21
    mass = []
    for x, block in zip(ctx.gens(), buckets):
        mass.append(sum(range(1, len(block) + 1)))
        for j, e in enumerate(block, 1):
            t[e] = j * x
    V = Z([u + v for u, v in zip(C.transpose().tolist(), Y.tolist())])
    H = Z(
        [
            [c * z for c in u for z in v]
            for u, v in zip(C.transpose().tolist(), V.tolist())
        ]
    ).transpose()
    if H.rank() < 21:
        p = ctx.constant(0)
    else:
        # Constant part of a 36x36 determinant. Eliminate the 21 edge columns.
        J = []
        for j in reversed(range(36)):
            if Z([H.tolist()[k] for k in J + [j]]).rank() > len(J):
                J.append(j)
        K = [j for j in range(36) if j not in J]
        H0 = Z([H.tolist()[j] for j in J])
        H1 = Z([H.tolist()[j] for j in K])
        F = H1 * H0.inv()
        R = K + J
        parity = (-1) ** sum(i > j for n, i in enumerate(R) for j in R[n + 1 :])
        W = [
            [sum(C[h, e] * V[e, k] * t[e] for e in range(21)) for k in range(9)]
            for h in range(4)
        ]
        rows = []
        denominator = 1
        for l, k in enumerate(K):
            z = [Q(0)] * 36
            z[k] = Q(1)
            for j, a in enumerate(J):
                z[a] = -F[l, j]
            v, d = M([z]).numer_denom()
            denominator *= int(d)
            rows.append(
                [
                    sum((v[0, 9 * i + j] * W[h][j] for j in range(9)), ctx.constant(0))
                    for i, h in product(range(4), repeat=2)
                    if (i, h) != (3, 3)
                ]
            )
        p = parity * int(H0.det()) * det(rows, ctx) // denominator
    for seed in [7, 31]:
        times = [60 * ((e**3 + seed * e + 3 * seed) % 43 + 1) for e in range(21)]
        lap = M([[Q(x, t) for x in row] for row, t in zip(B.tolist(), times)])
        A = M(B.transpose()) * lap
        Y = lap * A.solve(M(rhs))
        U = A.det() * prod(times)
        co = M(
            [
                [C[j, e] * Y[e, l] for e in range(20)]
                for l, j in product(range(5), range(4))
            ]
        )
        c = co.det() * U**4 / times[20]
        assert p(*[sum(times[e] for e in b) // h for b, h in zip(buckets, mass)]) == c
    raw = Counter()
    for exps, coeff in p.terms():
        q, r = divmod(int(coeff), prod(a ** int(e) for a, e in zip(mass, exps)))
        assert not r
        A = [int(e) + len(b) for e, b in zip(exps, buckets)]
        powers = tuple(sum(A[k] for k in h) for h in chains)
        raw[powers] += q * prod(
            factorial(a - 1) // factorial(len(b) - 1) for a, b in zip(A, buckets)
        )
    return len(p), {p: c for p, c in raw.items() if c}


def selection(wave, arrangements):
    for shape, positions, C, core in arrangements:
        if all(
            Z(
                [C.transpose().tolist()[j] for j, a in zip(positions, wave) if a == k]
            ).rank()
            == wave.count(k)
            for k in range(5)
        ):
            yield shape, core


@cache
def maps(edges):
    target = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))
    maps = []
    for d in nx.algorithms.isomorphism.GraphMatcher(
        nx.Graph(target), nx.Graph(edges)
    ).isomorphisms_iter():
        t = list(map(frozenset, edges))
        maps.append([t.index(frozenset((d[a], d[b]))) for a, b in target])
    assert len(maps) == 12
    return maps


def integrate(core, poly):
    phi = maps(tuple(core))
    out = Counter()
    for p, c in poly.items():
        assert min(p) > 0 and max(p) < 9 and sum(p) == 36
        key = min(tuple(p[j] for j in t) for t in phi)
        out[key] += Q(c, prod(factorial(x - 1) for x in p))
    return {p: c for p, c in out.items() if c}


def main():
    counts, candidates = candidate_data()
    doc = json.loads(RECORD.read_bytes())
    assert {str(k): v for k, v in counts.items()} == doc["shapes"]
    blocks = []
    keys = set()
    for item in doc["rows"]:
        wave = item["wave"]
        seen = []
        for shape, core in selection(wave, candidates):
            p, w, s, r = shape
            ident = [p, list(w), [s] if s != -1 else [], r]
            (value,) = [a for a in item["rows"] if a["shape"] == ident]
            chi, *args = graph(shape, wave)
            assert chi == value["chi"]
            count, poly = signedpoly(*args)
            assert count == value["monomials"] and len(poly) == value["merged"]
            data = integrate(core, poly) if count else {}
            keys.update(data)
            blocks.append((value, chi, data))
            seen.append(shape)
        assert len(seen) == len(item["rows"]) == 6
    table = json.loads(PERIOD.read_bytes())
    assert table["q"] == "9"
    rows = {
        tuple(p): [Q(v.get(k, "0")) for k in ("1", "z3", "z5")]
        for p, v in table["values"]
        if tuple(p) in keys
    }
    assert set(rows) == keys
    answers = []
    for n, item in enumerate(doc["rows"]):
        totals = [Q(0)] * 3
        terms = 0
        for value, chi, d in blocks[6 * n : 6 * n + 6]:
            terms += len(d)
            vector = [
                sum((chi * z * rows[p][j] for p, z in d.items()), Q(0))
                for j in range(3)
            ]
            assert list(map(str, vector)) == value["value"]
            totals = [a + 3 * b for a, b in zip(totals, vector)]
        assert list(map(str, totals)) == item["total"]
        answers.append(dict(orbits=terms, total=list(map(str, totals))))
    mat = M([list(map(Q, r["total"])) for r in answers])
    assert str(mat.det()) == doc["determinant"] and mat.inv() == M(
        [list(map(Q, r)) for r in doc["inverse"]]
    )
    return dict(
        shapes=dict(counts),
        placements=3 * len(candidates),
        laplace_checks=2 * len(blocks),
        prism_orbits=len(keys),
        sums=answers,
        determinant=str(mat.det()),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))

"""Rooted source regeneration, independent support and rank certificates on W4."""

import json, random
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import prod, comb
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as M, fmpz_mat as Z, nmod_mat as N

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "explore/circuit-general"
HIST = ROOT / "fiveloop"
FIRST = ROOT / "twistor-completion/first"
P = 2147483629


def read(path):
    return json.loads(path.read_bytes())


def digest(x):
    return sha256(json.dumps(x).encode()).hexdigest()


def original(i, r):
    v = [j for j in range(12) if j != r["O"]] + [r["O"]]
    E = sorted(sorted((v.index(a), v.index(b))) for a, b in r["edges"])
    rng = random.Random(1000 * i + 7)
    sources = [[0] * 3 for _ in v]
    for z in r["S0"]:
        if z != v[-1]:
            sources[v.index(z)] = [rng.randint(-3, 3) for _ in range(3)]
    sources[-1] = [-sum(col) for col in zip(*sources[:-1])]
    return E, sources


def chart(E, S, witness):
    D = Z([[int(a == j) - int(b == j) for a, b in E] for j in range(11)])
    C, k = D.nullspace()
    G, l = Z([u + [-x for x in v] for u, v in zip(D.tolist(), S)]).nullspace()
    assert (k, l) == (5, 8)
    C = Z([u[:5] for u in C.tolist()])
    G = Z([u[:8] for u in G.tolist()[:16]])
    assert C.rank() == 5 and G.rank() == 8
    # Choose a unimodular cycle frame, with positive combined determinant.
    H = (C.transpose() * C).det()
    assert H == (D * D.transpose()).det()
    if Z(D.tolist() + C.transpose().tolist()).det() < 0:
        for j in range(16):
            C[j, 0] = -C[j, 0]
    if witness["density_status"] == "zero":
        assert witness["sources"] == S[:11] and witness["edges"] == E
        Y = M(D.transpose()) * M(D * D.transpose()).solve(M(S[:11]))
        t = witness["resistance_shift"]
        assert any(t)
        assert not (
            C.transpose()
            * M(
                [
                    [Q(z) * int(s) for z in c + y]
                    for s, c, y in zip(t, C.tolist(), Y.tolist())
                ]
            )
        ).rank()
    else:
        t = witness["times"]
        R = M([[Q(z, int(s)) for z in c] for s, c in zip(t, D.transpose().tolist())])
        A = M(D) * R
        Y = R * A.solve(M(S[:11]))
        U = A.det() * prod(t)
        J = M(
            [
                [Y[e, j] * C[e, k] for e in range(1, 16)]
                for j in range(3)
                for k in range(5)
            ]
        )
        assert J.det() / U**3 / t[0] == Q(witness["density"])
    return D, C.tolist(), G.tolist()


@lru_cache(None)
def bounds(s):
    n = 60
    v = sum(
        Q((-1) ** j * comb(k, j), 2 ** (k + 1) * (j + 1) ** s)
        for k in range(n)
        for j in range(k + 1)
    )
    return (v / (1 - Q(1, 2 ** (s - 1))), (v + Q(1, 2**n)) / (1 - Q(1, 2 ** (s - 1))))


def direct(g, S, D, d):
    K = list(map(Q, g["bare"]))
    assert K[0] and len(K) == 3
    Y = [[[Q(z) for z in w] for w in e] for e in g["all_currents"]]
    assert len(Y) == 16 and all(len(e) == 3 for e in Y)
    assert M(D) * M([sum(e, []) for e in Y]) == M(
        [[z * x for z in w for x in K] for w in S[:-1]]
    )
    intervals = [(1, 1), bounds(3), bounds(5)]
    signs = []
    for edge in Y:
        for v in edge:
            assert all(v[: d + 1]) and not any(v[d + 1 :])
            a, b = [
                sum(op(x * z for z in t) for x, t in zip(v, intervals))
                for op in (min, max)
            ]
            assert a * b > 0
            signs.append(1 if a > 0 else -1)
    return signs


def required(charts, k, mode):
    choices = list(combinations(range(16), k))
    trace = []
    for i, d, C, G in charts:
        prev = len(choices)
        if mode == "first":
            choices = [
                t
                for t in choices
                if Z([G[j] for j in t]).rank() >= d + 3
                and Z([C[j] for j in t]).rank() >= d + 2
            ]
        else:
            choices = [
                t
                for t in choices
                if (r := Z([C[j] for j in t]).rank())
                >= (3 if mode == "rational" else d + 2)
                and Z([G[j] for j in t]).rank() == r + 3
            ]
        if len(choices) < prev:
            trace.append((i, len(choices)))
        if not choices:
            break
    return choices, dict(count=len(choices), trace=trace, digest=digest(choices))


def test(g, d, with_bare, choices):
    def mod(z):
        z = Q(z)
        return int(z.p) * pow(int(z.q), -1, P) % P

    K = list(map(mod, g["bare"]))
    X = []
    for e in g["all_currents"]:
        row = []
        for v in e:
            z = list(map(mod, v[: d + 1]))
            row.append(
                [(x * K[0] - z[0] * b) % P for x, b in zip(z[1:], K[1:])]
                if with_bare
                else z
            )
        X.append(row)
    m = d + 1 - with_bare
    points = [
        [[((x + t * y + w * z) % P) for x, y, z in zip(*r)] for r in X]
        for t in range(m + 1)
        for w in range(m + 1 - t)
    ]

    @lru_cache(None)
    def minor(U):
        return [N([Q0[e] for e in U], P).det() for Q0 in points]

    for T in choices:
        if with_bare:
            mtx = N([sum(X[j], []) for j in T], P).transpose()
            t, r = mtx.rref()
            assert r >= m + 2
            T = [
                T[next(i for i, v in enumerate(row) if v)]
                for row in t.tolist()[: m + 2]
            ]
        assert N([minor(S) for S in combinations(T, m)], P).rank() == len(points)
    minor.cache_clear()


def inputs():
    a = read(HIST / "enum_d3.json")["twistor"]
    legends = read(FIRST.parent / "kernels.json")
    witness = {
        r["index"]: r
        for r in map(
            json.loads,
            (HIST / "source_rank/density_certificates.jsonl").read_bytes().splitlines(),
        )
        if r["family"] == "twistor"
    }
    zero = []
    charts = []
    for i, r in enumerate(a["tree"] + a["unicyclic"]):
        if r["core"] != "W4":
            continue
        u = legends[i]
        E, S = original(i, r)
        assert (
            i == u["index"]
            and r["cls"] == u["classification"]
            and (E, S) == (u["original_edges"], u["full_balanced_sources"])
        )
        D, C, G = chart(E, S, witness[i])
        if witness[i]["density_status"] == "zero":
            assert not any(map(Q, u["channels"].values()))
            zero.append(i)
        else:
            charts.append((i, int(r["cls"][1]), C, G))
    assert zero == [286, 298, 321, 322, 334]
    assert Counter(t[1] for t in charts) == {1: 72, 2: 114}
    return charts, zero, legends


def run():
    charts, zero, legends = inputs()
    labels, h = required(charts, 5, "first")
    small, k = required(charts, 8, "rational")
    padded, w = required(charts, 9, "closed")
    assert [len(v) for v in (labels, small, padded)] == [284, 0, 389]
    nests = [(v, t) for v in labels for t in padded if set(v) <= set(t)]
    assert nests
    witnesses = {}
    records = {}
    used = set()
    for tag, file in [("wheels", "wheels"), ("r14", "wheel_r14"), ("r24", "wheel_r24")]:
        for v in map(
            json.loads,
            (HERE / f"2026-12-13-twistor-{tag}.jsonl").read_bytes().splitlines(),
        ):
            if legends[v["index"]]["core"] == "W4":
                assert v["index"] not in witnesses
                witnesses[v["index"]] = v
        for v in read(FIRST / (file + ".json")):
            if legends[v["index"]]["core"] == "W4":
                assert v["index"] not in records
                records[v["index"]] = v
    assert witnesses.keys() == records.keys() == {i for i, *_ in charts}
    group = Counter()
    signs = []
    for i, d, C, G in charts:
        r = legends[i]
        g = records[i]
        V = witnesses[i]
        assert g["weights"] == [0, 3, 5]
        assert V["bare"] == g["bare"] == [r["channels"][k] for k in ("0", "3", "5")]
        assert V["current_sha256"] == digest(g["all_currents"])
        assert (
            V["cotrees"] == g["cotrees"]
            and V["histograms"] == g["report"]["histograms"]
        )
        D = Z(
            [
                [int(u == j) - int(v == j) for u, v in r["original_edges"]]
                for j in range(11)
            ]
        )
        s = direct(g, r["full_balanced_sources"], D, d)
        signs.append((i, s))
        group[d, "positive"] += s.count(1)
        group[d, "negative"] += s.count(-1)
        group[d, "terms"] += g["terms"]
        group[d, "histograms"] += V["histograms"]
        group[d, "solves"] += sum(w["nodes"] for w in V["geometry"])
        test(g, d, False, labels)
        test(g, d, True, padded)
    return dict(
        zero=zero,
        terms={
            level: {k: v for (d, k), v in group.items() if d == level}
            for level in [1, 2]
        },
        signs=digest(signs),
        first=h,
        lower=k,
        padding=w,
        nests=dict(count=len(nests), first=nests[0], sha256=digest(nests)),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))

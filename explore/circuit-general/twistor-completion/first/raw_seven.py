"""Minimum shared original first support on all 533 nonzero rooted charts."""

from itertools import combinations
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from universal_norm import RESERVE, cases, residues
from cycle_ranks import algebra, minors, primitive
from wheel_rank import Q, Z, Mod, ranker, coefficient_rows

HERE = Path(__file__).resolve().parent


def digest(v):
    return sha256(json.dumps(v).encode()).hexdigest()


def topological(table, size):
    T = list(combinations(range(16), size))
    data = []
    for g in reversed(table):
        if g["classification"][0] != "R" or not any(map(Q, g["channels"].values())):
            continue
        d = int(g["classification"][1])
        if size == 6:
            want = 3 if d == 1 else 4
            full = 4
        else:
            want = d + 2
            full = d + 3
        E = g["original_edges"]
        source = g["full_balanced_sources"]
        new = []
        for S in T:
            a = list(range(12))
            for j, (i, k) in enumerate(E):
                if j in S:
                    continue
                u, v = a[i], a[k]
                if u != v:
                    a = [v if x == u else x for x in a]
            b = size + 1 - len(set(a))
            if b < want:
                continue
            if b < full:
                h = Z(
                    [
                        [
                            sum(w[j] for x, w in zip(a, source) if x == y)
                            for j in range(3)
                        ]
                        for y in sorted(set(a))
                    ]
                ).rank()
                if b + h < full:
                    continue
            new.append(S)
        if len(new) < len(T):
            data.append([g["index"], len(new)])
        T = new
    assert len(T) == {6: 1700, 7: 228}[size]
    return T, data


def independent(rows, S):
    order = []
    for e in S:
        if Z([rows[i] for i in order + [e]]).rank() > len(order):
            order.append(e)
    return order


def drop(rows, labels, d):
    # Full-rank flattened row basis and exact trace signature.
    chosen = independent(rows, labels)
    assert len(chosen) == d + 1
    F = [primitive(a) for a in minors([rows[e] for e in chosen], d, d)]
    a = algebra(F, d)
    return dict(
        edges=chosen,
        signs=a["trace_signs"],
        real=a["real"],
        polynomial=digest([hex(v) for v in a["polynomial"]]),
    )


def lower(table, archive):
    T, trace = topological(table, 6)
    pencils = []
    data = {}
    for g, rec, d in cases(archive):
        i = g["index"]
        if d != 3 or i > 506:
            continue
        _, M, J = coefficient_rows(rec, g)
        quotient = [[v for row in zip(*h) for v in row] for h in J]
        data[i] = [[v for row in zip(*h) for v in row] for h in M]
        D = Z(
            [
                [int(a == k) - int(b == k) for a, b in g["original_edges"]]
                for k in range(11)
            ]
        )
        C, r = D.nullspace()
        X = [v[:r] for v in C.tolist()]
        assert r == 5 and Z([p + q for p, q in zip(X, quotient)]).rank() == 5
        groups = {}
        for S in T:
            v, n = Z([X[e] for e in S]).nullspace()
            if not n:
                continue
            assert n == 1
            key = tuple(primitive([row[0] for row in v.tolist()]))
            if next(k for k in key if k) < 0:
                key = tuple(-k for k in key)
            groups.setdefault(key, []).append(S)
        for key, group in groups.items():
            a = drop(quotient, group[0], 3)
            if not a["real"]:
                continue
            for S in group:
                T.remove(S)
            pencils.append(dict(index=i, normal=key, count=len(group), **a))
    assert len(T) == 5 and sum(t["count"] for t in pencils) == 1695
    last = []
    for S, i in zip(T, [445, 501, 435, 445, 445], strict=True):
        a = drop(data[i], S, 4)
        assert a["real"] > 0
        last.append(dict(index=i, selection=S, **a))
    return dict(trace=trace, pencils=pencils, last=last)


def upper(table, archive):
    T, trace = topological(table, 7)
    counts = Counter()
    checks = []
    for g, rec, d in cases(archive):
        i = g["index"]
        A = residues(rec, d, RESERVE)
        rows = [[[v for v in h[k :: d + 1]] for k in range(d + 1)] for h in A]
        rank = ranker(rows, RESERVE)
        tests = []
        for S in T:
            v, n = Mod([A[e] for e in S], RESERVE).transpose().rref()
            assert n >= d + 3
            E = tuple(
                S[next(k for k, x in enumerate(row) if x)]
                for row in v.tolist()[: d + 3]
            )
            if not rank(E):
                E = next(U for U in combinations(S, d + 3) if rank(U))
            tests.append((E, rank(E)))
        checks.append([i, d, digest(tests)])
        counts[d] += 1
    if not archive:
        assert counts == {0: 109, 1: 196, 2: 167, 3: 61}
    return dict(sets=T, trace=trace, counts=dict(sorted(counts.items())), tests=checks)


def run(archive=None):
    L = json.loads((HERE.parent / "kernels.json").read_bytes())
    return dict(lower=lower(L, archive), upper=upper(L, archive))


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))

"""Sharp simultaneous real first rank on all historical W5 graphs."""

from itertools import combinations
from functools import lru_cache
from math import gcd
import json
from pathlib import Path
from wheel_rank import rational, coefficient_rows, ranker, Z, Q

HERE = Path(__file__).resolve().parent
SIX = (3, 4, 6, 7, 14, 15)
MOD = 2147483647


def testcuts(M, cycle, T):
    ok = []

    @lru_cache(None)
    def determinant(I, w):
        return int(
            Z([[sum(v * a for v, a in zip(w, c)) for c in M[j]] for j in I]).det()
        )

    for S in T:
        ms = [cycle[e] for e in S]
        v, n = Z(ms).transpose().nullspace()
        if not n:
            continue
        assert n == 1
        rel = [int(t[0]) for t in v.tolist()]
        h = next(j for j in range(5) if rel[j])
        I = S[:h] + S[h + 1 :]
        cols = [
            [sum(v * M[e][k][i] for e, v in zip(S, rel)) for i in range(3)]
            for k in range(4)
        ]
        assert Z(cols).rank() <= 1
        B, r = Z(cols).nullspace()
        U = [tuple(map(int, j)) for j in list(zip(*B.tolist()))[:r]]
        X = []
        for a, b in combinations(U, 2):
            for u, v in [
                (1, 0),
                (0, 1),
                (1, 1),
                (1, -1),
                (2, 1),
                (2, -1),
                (1, 2),
                (1, -2),
                (3, 1),
                (3, -1),
                (1, 3),
                (1, -3),
                (2, 3),
                (2, -3),
                (3, 2),
                (3, -2),
            ]:
                z = tuple(u * i + v * j for i, j in zip(a, b))
                d = gcd(*z)
                w = tuple(j // d for j in z)
                value = determinant(I, w)
                if X and X[0][0] * value < 0:
                    assert Z([X[0][1], w]).rank() == 2
                    ok.append((S, I, X[0][1], w))
                    break
                X.append((value, w))
            else:
                continue
            break
    return ok


def census(L):
    four = list(combinations(range(16), 4))
    small = {}
    five = list(combinations(range(16), 5))
    six = list(combinations(range(16), 6))
    history = []
    C = {}
    for g in L:
        if g["core"] != "W5" or not any(map(Q, g["channels"].values())):
            continue
        i = g["index"]
        d = int(g["classification"][1:])
        D = [
            [int(a == k) - int(b == k) for a, b in g["original_edges"]]
            for k in range(11)
        ]
        A, c = Z(D).nullspace()
        B, f = Z([a + b for a, b in zip(D, g["full_balanced_sources"])]).nullspace()
        assert (c, f) == (5, 8)
        rows = A.tolist()
        full = B.tolist()[:16]
        C[i] = rows
        before = (len(five), len(six))
        if d == 3:
            four = [s for s in four if Z([rows[e] for e in s]).rank() == 4]
            five = [s for s in five if Z([rows[e] for e in s]).rank() >= 4]
        six = [
            s
            for s in six
            if Z([rows[e] for e in s]).rank() >= d + 2
            and Z([full[e] for e in s]).rank() >= d + 3
        ]
        if before != (len(five), len(six)):
            history.append([i, len(five), len(six)])
    assert len(C) == 117 and len(five) == 542 and six == [SIX]
    assert len(four) == 8
    for t in four:
        for i in C:
            if L[i]["classification"] == "R2" and Z([C[i][e] for e in t]).rank() == 3:
                small[t] = i
                break
    assert set(four) - set(small) == {(2, 3, 4, 14)}
    return five, C, history, [[t, small.get(t)] for t in four]


def run(archive=None):
    L = json.loads((HERE.parent / "kernels.json").read_bytes())
    T, C, trace, four = census(L)
    cuts = {}
    records = []
    if archive:
        data = [json.loads(p.read_bytes()) for p in archive.glob("*/wheel.json")]
    else:
        data = [
            v
            for name in ("wheels", "prior", "wheel_r25", "wheel_r35")
            for v in json.loads((HERE / (name + ".json")).read_bytes())
        ]
    for rec in sorted(data, key=lambda v: v["index"]):
        i = rec["index"]
        if i not in C:
            continue
        d, M, _ = coefficient_rows(rec, L[i])
        if d == 3 and T:
            ok = testcuts(M, C[i], T)
            if ok:
                cuts[i] = ok
                for s in ok:
                    T.remove(s[0])
        rank = ranker(M, MOD)
        subset = next(E for E in combinations(SIX, d + 3) if rank(E))
        small = (3, 4, 7, 14, 15)
        short = next((s for s in combinations(small, d + 3) if rank(s)), None)
        if short:
            proof = dict(subset=short, determinant=rank(short))
        else:
            minor, prime = rational(M, small)
            proof = dict(subset=minor, prime=prime)
        records.append([i, subset, rank(subset), proof])
    assert not T and sum(map(len, cuts.values())) == 542
    if not archive:
        assert [i for i, s, k, p in records] == list(C)
    return dict(trace=trace, cuts=cuts, six=SIX, four=four, records=records)


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))

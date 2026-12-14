"""Original edge sets retaining every wheel coefficient channel in every direction."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from math import lcm, gcd, prod
from pathlib import Path
import json
import numpy as np
from sympy import primerange
from flint import fmpq as Q, fmpz_mat as Z, nmod_mat as Mod, fmpq_mat
from moments import inputs, complete, HERE


def grid(m):
    return [(1, a, b) for a in range(m + 1) for b in range(m + 1 - a)]


def evaluated(rows, w):
    return [[sum(x * y for x, y in zip(c, w)) for c in row] for row in rows]


def coefficient_rows(rec, legend):
    r = int(legend["classification"][1:])
    assert r in (1, 2, 3)
    assert rec["weights"][: r + 1] == [0] + list(range(3, 2 * r + 2, 2))
    assert rec["bare"] == [legend["channels"][str(w)] for w in rec["weights"]]
    assert all(
        not Q(z) for col in rec["all_currents"] for word in col for z in word[r + 1 :]
    )
    P = [
        [[Q(word[k]) for word in row] for k in range(r + 1)]
        for row in rec["all_currents"]
    ]
    D = lcm(*(int(x.q) for h in P for row in h for x in row))
    M = [[[int(D * x) for x in row] for row in h] for h in P]
    X = list(map(Q, rec["bare"][: r + 1]))
    A = [int(lcm(*(int(y.q) for y in X)) * x) for x in X]
    j = next(i for i, x in enumerate(A) if x)
    J = [
        [
            [A[j] * a - A[k] * b for a, b in zip(h[k], h[j])]
            for k in range(r + 1)
            if k != j
        ]
        for h in M
    ]
    return r, M, J


@lru_cache(maxsize=3)
def interpolate(m):
    t = [(m - i - j, i, j) for i in range(m + 1) for j in range(m - i + 1)]
    D = Z([[prod(a**b for a, b in zip(p, h)) for h in t] for p in grid(m)])
    X = fmpq_mat(D).inv()
    H = lcm(*(int(x.q) for row in X.tolist() for x in row))
    Y = Z([[int(x * H) for x in row] for row in X.tolist()])
    return t, Y.transpose()


@lru_cache(maxsize=None)
def projective(m, p):
    return np.array(
        [
            [prod(a**b for a, b in zip((x, y, z), h)) % p for h in interpolate(m)[0]]
            for x in [0, 1]
            for y in range(p)
            for z in range(p)
            if x or y == 1 or y == 0 and z == 1
        ],
        dtype=np.int64,
    ).T


def rational(M, E):
    m = len(M[0])
    H = interpolate(m)[1]
    W = [evaluated(M, w) for w in grid(m)]

    @lru_cache(maxsize=None)
    def minor(T):
        X = Z([[int(Z([V[e] for e in T]).det()) for V in W]]) * H
        out = [int(v) for v in X.tolist()[0]]
        d = gcd(*out)
        return tuple(x // d for x in out) if d else (0,) * len(out)

    def prime(T):
        pols = [minor(J) for J in combinations(T, m)]
        for p in primerange(2, 128):
            values = (
                np.array([[v % p for v in r] for r in pols], dtype=np.int64)
                @ projective(m, p)
                % p
            )
            if np.all(np.any(values, axis=0)):
                return int(p)

    for T in combinations(E, m + 1):
        p = prime(T)
        if p:
            return T, p
    return None


def ranker(M, p):
    m = len(M[0])
    W = [[[v % p for v in row] for row in evaluated(M, w)] for w in grid(m)]

    @lru_cache(maxsize=None)
    def minor(E):
        return [int(Mod([X[i] for i in E], p).det()) for X in W]

    def check(E):
        return int(Mod([minor(T) for T in combinations(E, m)], p).det())

    return check


def nested(M, J, C, full, r, p):
    rank_first = ranker(M, p)
    rank_cycle = ranker(J, p)
    for T in combinations(range(16), r + 2):
        if Z([C[e] for e in T]).rank() != r + 2:
            continue
        extra = [
            j
            for j in range(16)
            if j not in T and Z([C[e] for e in T + (j,)]).rank() == r + 2
        ]
        if len(extra) < 3:
            continue
        proof = rank_cycle(T)
        if not proof:
            continue
        for B in combinations(extra, 3):
            E = tuple(sorted(T + B))
            if Z([full[e] for e in E]).rank() != r + 5:
                continue
            for F in combinations(E, r + 3):
                u = rank_first(F)
                if u:
                    small = rational(M, F)
                    if not small:
                        continue
                    return dict(
                        rational=small[0],
                        rational_prime=small[1],
                        prime=p,
                        cycle=T,
                        cycle_det=proof,
                        first=F,
                        first_det=u,
                        padding=E,
                    )
    return None


def check(rec, data, legends):
    i = rec["index"]
    r, M, J = coefficient_rows(rec, legends[i])
    graph = complete.SeriesReduction(*data[i])
    C = [list(u) for u in zip(*graph.C)]
    assert all(x.denominator == 1 for row in graph.y0 for x in row)
    full = [a + list(map(int, b)) for a, b in zip(C, graph.y0)]
    witness = nested(M, J, C, full, r, 2147483647)
    assert witness is not None, i

    def rank(T):
        return Z([[row[j] for row in M[e]] for e in T for j in range(3)]).rank()

    singles = [rank([e]) for e in range(16)]
    small_pairs = [T for T in combinations(range(16), 2) if rank(T) < r + 1]
    return dict(
        index=i, level=r, edge_ranks=singles, deficient_pairs=small_pairs, **witness
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("file", type=Path, nargs="?", default=HERE / "wheels.json")
    args = p.parse_args()
    data = inputs()
    legends = json.loads((HERE.parent / "kernels.json").read_text())
    if args.file.is_file():
        rows = json.loads(args.file.read_text())
    else:
        rows = sorted(
            [json.loads(f.read_text()) for f in args.file.glob("*/wheel.json")],
            key=lambda x: x["index"],
        )
    print(json.dumps([check(r, data, legends) for r in rows], indent=1))

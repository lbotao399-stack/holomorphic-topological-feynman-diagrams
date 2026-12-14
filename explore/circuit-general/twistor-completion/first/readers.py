"""Small edge sets retaining both tetrahedral channels in prescribed current directions."""

from itertools import combinations, product
from math import gcd, lcm
from argparse import ArgumentParser
import json
from flint import fmpq as Q, fmpz_mat as Z
from pathlib import Path
from sympy import primerange
from moments import inputs


def cubic(M, T):
    out = [0] * 4
    for b in product(range(2), repeat=3):
        out[sum(b)] += int(Z([M[e][j::2] for e, j in zip(T, b)]).det())
    d = gcd(*out)
    if not d:
        return None
    u = next(v for v in out if v)
    if u < 0:
        d = -d
    return [v // d for v in out]


def prime(P):
    if not P or not P[-1] or not P[0]:
        return None
    for q in primerange(2, 300):
        a, b, c, d = [v % q for v in P]
        if d and all((((d * x + c) * x + b) * x + a) % q for x in range(q)):
            return int(q)
    return None


def sharp(M, cy):
    for T in combinations(range(16), 6):
        C = Z([cy[e] for e in T])
        if C.rank() != 3:
            continue
        D = Z([M[e] for e in T])
        if not D.det():
            continue
        polys = {S: cubic(M, S) for S in combinations(T, 3)}
        for J, v in polys.items():
            p = prime(v)
            if p:
                for K, w in polys.items():
                    if len(set(J) | set(K)) == 4 and w and w != v:
                        return dict(
                            six=T,
                            det=str(D.det()),
                            triple=J,
                            cubic=list(map(str, v)),
                            prime=p,
                            other=K,
                            second_cubic=list(map(str, w)),
                        )
    raise ArithmeticError("no nested sharp subsets")


def check(rec, case):
    G, src = case
    cy = [list(u) for u in zip(*G.cycle_matrix())]
    F = [[Q(x) for pair in row for x in pair] for row in rec["all_currents"]]
    D = lcm(*(int(x.q) for row in F for x in row))
    M = [[int(x * D) for x in row] for row in F]
    data = sharp(M, cy)
    return dict(index=rec["index"], scale=str(D), **data)


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("file", type=Path)
    args = p.parse_args()
    data = inputs()
    rows = (
        json.loads(args.file.read_text())
        if args.file.is_file()
        else sorted(
            (json.loads(v.read_text()) for v in args.file.glob("*/channels.json")),
            key=lambda q: q["index"],
        )
    )
    print(json.dumps([check(r, data[r["index"]]) for r in rows], indent=1))

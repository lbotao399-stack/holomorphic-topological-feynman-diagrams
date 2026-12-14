"""Uniform subsets of historical edge indices over every nonzero tetrahedral R1 case."""

from itertools import combinations
from functools import lru_cache
from argparse import ArgumentParser
from pathlib import Path
from math import lcm
import json
from flint import fmpq as Q, fmpz_mat as Z, fmpz_poly as Poly
from census import selected
from moments import inputs, complete
from readers import cubic, prime


def topology(ids):
    data = inputs()
    choices = list(combinations(range(16), 8))
    steps = []
    for i in ids:
        graph = complete.SeriesReduction(*data[i])
        C = [list(v) for v in zip(*graph.C)]
        assert all(x.denominator == 1 for row in graph.y0 for x in row)
        full = [v + list(map(int, y)) for v, y in zip(C, graph.y0)]

        def good(T):
            r = Z([C[e] for e in T]).rank()
            return r >= 3 and Z([full[e] for e in T]).rank() == r + 3

        fewer = [T for T in choices if good(T)]
        if len(fewer) < len(choices):
            steps.append([i, len(fewer)])
        choices = fewer
    return choices, steps


def channels(rows, eights):
    triples = list(combinations(range(16), 3))
    fours = list(combinations(range(16), 4))
    arithmetic = []
    for rec in rows:
        i = rec["index"]
        raw = [[Q(x) for pair in row for x in pair] for row in rec["all_currents"]]
        D = lcm(*(int(x.q) for row in raw for x in row))
        M = [[int(x * D) for x in row] for row in raw]
        a, b = map(Q, rec["bare"])
        scale = lcm(int(a.q), int(b.q))
        a, b = int(scale * a), int(scale * b)
        nonbare = [[b * u - a * v for u, v in zip(row[::2], row[1::2])] for row in M]
        assert all(Z([nonbare[e] for e in T]).rank() == 3 for T in eights)

        @lru_cache(maxsize=None)
        def det(T):
            return cubic(M, T)

        def rational(T):
            f = det(T)
            if not f or not f[-1] or not f[0]:
                return False
            if prime(f):
                return True
            factors = Poly(f).factor()[1]
            if any(g.degree() == 1 for g, h in factors):
                return False
            assert len(factors) == 1 and factors[0][1] == 1
            arithmetic.append((i, T))
            return True

        def algebraic(T):
            F = [det(K) for K in combinations(T, 3)]
            if not any(f and f[-1] for f in F):
                return False
            g = Poly([])
            for f in F:
                if f:
                    g = g.gcd(Poly(f))
                    if not g.degree():
                        return True
            return False

        triples = [T for T in triples if rational(T)]
        fours = [T for T in fours if algebraic(T)]
    nests = []
    for E in eights:
        for F in combinations(E, 4):
            if F in fours:
                for T in combinations(F, 3):
                    if T in triples:
                        nests.append(dict(three=T, four=F, eight=E))
    return dict(
        three=triples,
        four=fours,
        nested=nests,
        irreducible_without_small_prime=arithmetic,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument(
        "input", type=Path, default=Path(__file__).with_name("first.json"), nargs="?"
    )
    args = p.parse_args()
    ids = selected()
    if args.input.is_file():
        rows = json.loads(args.input.read_text())
        assert [r["index"] for r in rows] == ids
    else:
        rows = sorted(
            [json.loads(v.read_text()) for v in args.input.glob("*/channels.json")],
            key=lambda r: r["index"],
        )
        assert [r["index"] for r in rows] == ids[: len(rows)]
    E, steps = topology(ids)
    result = channels(rows, E)
    print(
        json.dumps(
            dict(topology=len(ids), numerical=len(rows), eight=E, cuts=steps, **result),
            indent=1,
        )
    )

"""Real lower bound and rational uniformity on the complete W4 family."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json

from cycle_ranks import (
    Z,
    PRIME,
    ranker,
    algebra,
    minors,
    primitive,
    sextic,
    private_factors,
)
from wheel_rank import coefficient_rows, Q

HERE = Path(__file__).resolve().parent
FOUR = (0, 1, 3, 4)
FIVE = FOUR + (6,)


def digest(poly):
    return sha256(json.dumps([hex(int(x)) for x in poly]).encode()).hexdigest()


def cycle_filter(indices, table):
    sets = list(combinations(range(16), 4))
    trace = []
    for i in indices:
        edges = table[i]["original_edges"]
        D = Z([[int(v == a) - int(v == b) for a, b in edges] for v in range(11)])
        C, n = D.nullspace()
        assert n == 5
        rows = C.tolist()
        old = len(sets)
        sets = [s for s in sets if Z([rows[v] for v in s]).rank() == 4]
        if len(sets) < old:
            trace.append([i, len(sets)])
    assert len(sets) == 18
    return sets, trace


def four_rows(M, T):
    return [[v for row in zip(*M[j]) for v in row] for j in T]


def main():
    table = json.loads((HERE.parent / "kernels.json").read_bytes())
    target = [
        g["index"]
        for g in table
        if g["core"] == "W4" and any(Q(s) for s in g["channels"].values())
    ]
    indices = [i for i in target if table[i]["classification"] == "R2"]
    assert (len(target), len(indices)) == (186, 114)
    data = {}
    for name in ("wheels", "wheel_r14", "wheel_r24"):
        for t in json.loads((HERE / (name + ".json")).read_bytes()):
            i = t["index"]
            if i in target:
                assert i not in data
                data[i] = t
    assert sorted(data) == target
    sets, trace = cycle_filter(indices, table)
    D = []
    records = []
    totals = Counter()
    obstructions = []
    for i in target:
        d, M, _ = coefficient_rows(data[i], table[i])
        det = ranker(M, PRIME)(FOUR if d == 1 else FIVE)
        assert det
        item = dict(index=i, determinant=det)
        if d == 2:
            if i == 244:
                for t in sets:
                    a = algebra(
                        [primitive(row) for row in minors(four_rows(M, t), 3, 3)], 3
                    )
                    assert a["real"] > 0
                    obstructions.append(
                        dict(
                            edges=t,
                            real=a["real"],
                            signs=a["trace_signs"],
                            polynomial=digest(a["polynomial"]),
                        )
                    )
            poly, real, proof = sextic(four_rows(M, FOUR))
            assert poly.degree() == 6
            totals[real] += 1
            D.append(poly.discriminant())
            item.update(real=real, primes=proof, polynomial=digest(poly))
        records.append(item)
    private = private_factors(D)
    assert len(private) == 114 and len(obstructions) == 18
    return dict(
        trace=trace,
        obstructions=obstructions,
        real=dict(sorted(totals.items())),
        real_total=sum(k * v for k, v in totals.items()),
        private=digest(private),
        records=records,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))

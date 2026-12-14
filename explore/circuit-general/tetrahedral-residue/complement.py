"""Symmetries of the complete period and all five-vertex cancellations to q=40."""

from fractions import Fraction as Q
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import json

from tetrahedron import FIVE

S5 = [
    [FIVE.index(tuple(sorted((p[i], p[j])))) for i, j in FIVE]
    for p in permutations(range(5))
]


def canonical(m):
    return max(tuple(m[i] for i in p) for p in S5)


def invert(m, n, i):
    out = []
    for (j, k), v in zip(FIVE, m):
        if i in (j, k):
            out.append(v)
        else:
            edge = tuple(sorted(set(range(5)) - {i, j, k}))
            out.append(n - m[FIVE.index(edge)])
    return tuple(out)


def complement(m, n):
    return tuple(n - a for a in m)


def conversions(m, n):
    return {canonical(m)} | {canonical(invert(m, n, i)) for i in range(5)}


def value(row):
    m = row["labels"]
    values = [
        Q(t) * prod(factorial(a) for a, e in zip(m, FIVE) if i in e)
        for i, t in enumerate(row["finite"])
    ]
    assert len(set(values)) == 1
    return values[0]


def blocks(record):
    n = record["q"] - 2
    known = {tuple(r["labels"]): value(r) for r in record["zeros"]}
    rest = set(known)
    output = []
    while rest:
        m = max(rest)
        a = conversions(m, n)
        b = conversions(complement(m, n), n)
        assert not a & b or a == b
        assert a | b <= rest
        assert all(known[k] == known[m] for k in a | b)
        assert all(conversions(k, n) == a for k in a)
        assert all(conversions(k, n) == b for k in b)

        def size(x):
            return 120 // sum(all(x[j] == x[p[j]] for j in range(10)) for p in S5)

        output.append(
            dict(
                q=n + 2,
                first=sorted(a),
                added=sorted(b - a),
                labelled=sum(size(x) for x in a | b),
                normalized=str(known[m]),
            )
        )
        rest -= a | b
    return output


def main():
    table = json.loads(Path(__file__).with_name("tetrahedron.json").read_text())
    out = [item for d in table["orbits"] for item in blocks(d)]
    assert len(set(z["normalized"] for z in out)) == len(out)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

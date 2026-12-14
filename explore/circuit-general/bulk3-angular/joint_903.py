"""Cross-check the splitting fields for the four-graph and pair measurements."""

from pathlib import Path
from collections import Counter
import json
from sympy import primerange

from direct_four import isolate, normal, previous, system
from pair_orbits import chart, dual, g, labels, m, resultant

HERE = Path(__file__).resolve().parent


def signs(discs):
    basis = {}
    primes = []
    for p in primerange(30011, 100000):
        residues = [int(d % p) for d in discs]
        if 0 in residues:
            continue
        row = sum(
            1 << j for j, d in enumerate(residues) if pow(d, (p - 1) // 2, p) == p - 1
        )
        while row and row.bit_length() in basis:
            row ^= basis[row.bit_length()]
        if row:
            primes.append(p)
            basis[row.bit_length()] = row
        if len(basis) == len(discs):
            return primes
    raise ArithmeticError(len(basis))


def check():
    four = json.loads((HERE / "direct_four.json").read_bytes())
    pairs = json.loads((HERE / "pair_twenty_one.json").read_bytes())
    discs = previous()
    assert len(discs) == 499
    seen = set()
    points = Counter()
    for row in four["generic"] + four["split"]:
        fields = row.get("factors", [row])
        if all(f["digest"] in seen for f in fields):
            continue
        polynomial = isolate(system(tuple(row["labels"])))
        pieces = {
            m.digest(list(map(str, normal(t)))): t for t, k in polynomial.factor()[1]
        }
        assert set(pieces) == {f["digest"] for f in fields}
        for f in fields:
            d = f["digest"]
            if d in seen:
                continue
            seen.add(d)
            t = pieces[d]
            assert t.degree() == f["degree"]
            points[t.degree()] += 1
            discs.append(t.discriminant())
    assert len(discs) == 672
    for i in pairs["indices"]:
        chart(i, discs)
    assert len(discs) == 693
    for row in pairs["pairs"]:
        blocks = g.pencil(*(g.load(i) for i in row["pair"]))
        forms = [m.cofactor(dual([U[i] for i in labels[:3]])) for U in blocks]
        f = resultant(*forms)
        assert f.degree() == 9 and m.digest(list(map(str, f))) == row["sha256"]
        discs.append(f.discriminant())
    assert len(discs) == 903
    return dict(
        four=sorted(points.items()),
        septic=499,
        individual=21,
        pair=210,
        pivots=signs(discs),
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))

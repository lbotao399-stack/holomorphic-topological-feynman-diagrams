"""Independent exact mixed controls from odd four-edge rings."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from ibp import audit, EDGE, HERE
from mzero import flip, evaluate


def alternate(p):
    cases = [([(4, 1, 3)], (0, 2, 4, 5), 1), ([(2, 0, 5), (0, 1, 2)], (0, 1, 4, 2), 3)]
    for seq, order, t in cases:
        row = p
        factor = 1
        degree = 0
        for triple in seq:
            data = flip(row, *triple)
            if not data:
                break
            row, f, d = data
            factor *= f
            degree += d
        else:
            i, j, k, l = order
            if row[EDGE[i, k]] or row[EDGE[j, l]]:
                continue
            rim = tuple(row[EDGE[z, w]] for z, w in zip(order, order[1:] + order[:1]))
            hub = tuple(row[EDGE[t, z]] for z in order)
            assert degree == 4 and all(z % 2 for z in rim)
            result = tuple(Fraction(str(factor * v)) for v in evaluate(rim, hub))
            yield len(seq), result


def baseline():
    leaves, _ = audit()
    return {p: d for p in sorted(leaves["mixed"]) if (d := list(alternate(p)))}


if __name__ == "__main__":
    out = baseline()
    stats = Counter()
    report = []
    for p, d in out.items():
        assert all(v == d[0][1] for n, v in d)
        stats[tuple(k for k, v in d)] += 1
        report.append([p, list(map(str, d[0][1]))])
    claimed = {
        tuple(p): v for p, v in map(json.loads, (HERE / "one.jsonl").read_text().splitlines())
    }
    for p, values in report:
        assert values[2] == "0" and claimed[p] == values[:2] + ["0"] * 3
    print(
        json.dumps(
            dict(
                single=stats[(1,)],
                double=stats[(2,)],
                total=len(report),
                sha256=sha256(json.dumps(report).encode()).hexdigest(),
            ),
            indent=2,
        )
    )

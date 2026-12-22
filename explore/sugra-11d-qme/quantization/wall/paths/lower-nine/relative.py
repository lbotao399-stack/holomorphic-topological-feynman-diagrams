"""Point cohomology on three nonlinear vector arguments. See README.md."""

import runpy
import tempfile
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path

paths = Path(__file__).resolve().parents[1]
test = runpy.run_path(str(paths / "spin-three.py"))
pairrank = test["pairrank"]
shifts = pairrank.shifts(3)


def weights(top):
    for weight in combinations_with_replacement(range(-3, top + 1), 5):
        if weight[-1] != top or weight[1] > 0:
            continue
        if sum(weight) < 4 or sum(-i for i in weight if i < 0) > 3:
            continue
        yield weight[::-1]


def differential(top):
    dims = {w: pairrank.size(w, shifts, 3) for w in weights(top)}
    data = []
    for w, d in dims.items():
        for n in (2, 3):
            columns = list(test["columns"](w, n))
            data.append(f"{n} {len(columns)} {d}")
            data.extend(columns)
    with tempfile.TemporaryDirectory() as tmp:
        (rows,) = test["spin"].run(
            Path(tmp), paths / "spin-three.cpp", [([], "\n".join(data) + "\n")]
        )
    assert len(rows) == 2 * len(dims)
    result = Counter()
    for j, (w, d) in enumerate(dims.items()):
        n2, c2, r2 = map(int, rows[2 * j].split())
        n3, c3, r3 = map(int, rows[2 * j + 1].split())
        assert (n2, n3) == (2, 3)
        assert r2 <= c2 and r3 <= c3 and r2 + r3 == d, (w, d, r2, r3)
        for i, v in enumerate((1, int(d > 0), d, r2, r3)):
            result[i] += v
    return result


if __name__ == "__main__":
    assert __debug__
    print("prime 1009")
    print("first row, types, nonempty, dimension, incoming, outgoing")
    total = Counter()
    for top in range(2, 10):
        row = differential(top)
        print(top, *(row[i] for i in range(5)), flush=True)
        total.update(row)
    print("total", *(total[i] for i in range(5)))

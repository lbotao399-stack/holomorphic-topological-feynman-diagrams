"""Raw invariant dimensions in the signed-form quotient, before transport."""

import json
import sys
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIQUENESS = HERE.parents[1] / "curvature-coupling/third-order/uniqueness"
sys.path.insert(0, str(UNIQUENESS))
import positive


def profiles():
    data = positive.compute()
    stored = json.loads((UNIQUENESS / "positive.json").read_text())
    assert all(
        stored[key] == value for key, value in json.loads(json.dumps(data)).items()
    )
    dims = {
        (s, r["n"], r["b"], r["n"] - r["w"]): d
        for r in data["rows"]
        for s, d in enumerate(r["dimensions"])
        if d
    }
    for q in range(4, 7):
        for s, b in product(range(6), range(16)):
            m = q + 10 + b - s
            for x in range(m + 1):
                w = q - s - x
                excess = 5 + 2 * s - b - m - x
                if w >= -1 or excess < 0 or excess % 2:
                    continue
                assert 9 <= m <= 15 - b
                # Every such feasible profile has a nonzero raw dimension here.
                yield q, s, m, b, x, w, dims[s, m, b, x]


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print("q s m b x signed_forms raw_dimension")
    dims = [0] * 7
    for row in profiles():
        print(*row)
        dims[row[0]] += row[-1]
    print("total dimensions", *dims[4:])
    ranks = []
    for q in (5, 6):
        with (HERE / f"into{q}.txt").open() as f:
            target, n = map(int, next(f).split())
            assert target == q
            ranks.append(n)
    assert ranks[1] == dims[6] and sum(ranks) == dims[5]
    print("dimension remaining if both minors are units", dims[5] - sum(ranks))
    for p in range(10):
        powers = []
        for v in range(10 - p + 1):
            w = 9 - p - v
            if w % 2:
                powers.append((w + 1) // 2)
        assert min(powers) == 0 and max(powers) == (10 - p) // 2
        print("overlap", p, "allowed powers", *sorted(powers))


if __name__ == "__main__":
    main()

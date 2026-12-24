"""Check the tree of transported multiplicities. No matrix ranks are recomputed."""

from collections import Counter
from pathlib import Path


def check(text):
    rows = {}
    carried = {}
    pairs = {}
    stages = Counter()
    sums = Counter()
    targets = {}
    done = []
    for line in text.splitlines():
        t = line.split()
        if t[0] == "reduced":
            i, j, old, rem = map(int, t[1:])
            assert (i, j) not in pairs and old >= rem >= 0
            pairs[i, j] = (old, rem)
        elif t[0] == "targets":
            targets[int(t[1])] = int(t[2])
        elif t[0] == "done":
            done.append(int(t[1]))
        elif t[0] in ("stage", "module"):
            h = int(t[1])
            path = tuple(map(int, t[2].split(",")))
            key = h, path
            if t[0] == "module":
                assert key not in carried and len(t) == h + 5
                carried[key] = int(t[3 + h])
                continue
            assert key not in rows and all(i >= 1 for i in path)
            assert key != (4, (1, 1))
            count, n, r, s, k = map(int, t[3:])
            assert count > 0 and n == r + s + k and min(r, s, k) >= 0
            rows[key] = k
            layer = h, h == 4 and path[:2] == (1, 1)
            stages[layer] += 1
            for i, v in enumerate((count, n, r, s, k)):
                sums[layer, i] += v
        else:
            assert t[0] in ("action", "quadratic", "symmetric")
    assert targets == {3: 2, 4: 23} and done == [3, 4]
    assert carried == {key: k for key, k in rows.items() if k}
    assert set(carried) | {(4, (1, 1))} == {
        (h, path[:-1]) for h, path in rows if len(path) > 1
    }
    assert set(pairs) == {(i, j) for i in (1, 2) for j in range(6)}
    assert pairs[1, 4] == (600, 311) and pairs[2, 4] == (2116, 600)
    totals = {
        layer: (n, *(sums[layer, i] for i in range(5))) for layer, n in stages.items()
    }
    assert totals == {
        (3, False): (45, 2342, 37223, 3958, 33019, 246),
        (4, False): (106, 5108, 201367, 29167, 171565, 635),
        (4, True): (22, 1258, 126910, 13683, 113188, 39),
    }
    print("transcript verified", len(rows), "stages", len(carried), "continuations")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check(Path(__file__).with_name("rank.log").read_text())

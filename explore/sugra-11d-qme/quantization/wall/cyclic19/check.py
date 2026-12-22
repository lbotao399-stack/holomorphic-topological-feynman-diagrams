"""Coverage and diagonal quotient multiplicities in six old-model comparisons."""

import sys
from collections import Counter
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "kernel"))
import characters as k

targets = [(13, 5, 1), (12, 6, 1), (11, 7, 1), (10, 6, 3), (11, 5, 2), (9, 6, 3)]


def include(c, s):
    return len(c) <= len(s) and all(m <= n for m, n in zip(c, s))


def expected():
    for m, src in [(12, [(6, 6)]), (14, [(10, 4)]), (16, k.diag)]:
        for q in range(m, 20):
            selected = [
                s for s in targets if sum(s) == q or (m < 16 and q <= sum(s) - 2)
            ]
            if not selected:
                continue
            x = k.char(lambda p, src=src: sum(k.extra(t, p) for t in src), q)
            for c, n in x.items():
                if any(include(c, s) for s in selected):
                    assert n > 0
                    yield m, k.label(c), n


if __name__ == "__main__":
    assert __debug__
    blocks = Counter()
    copies = Counter()
    rows = (here / "columns.txt").read_text().splitlines()
    req = list(expected())
    assert len(rows) == len(req)
    for line, (m, c, n) in zip(rows, req):
        a, b, d, *plans = line.split()
        assert (int(a), b, int(d)) == (m, c, n) and len(plans) == n
        blocks[m] += 1
        copies[m] += n
    for m in (12, 14, 16):
        print(m, "slots", blocks[m], "types", copies[m], "copies")

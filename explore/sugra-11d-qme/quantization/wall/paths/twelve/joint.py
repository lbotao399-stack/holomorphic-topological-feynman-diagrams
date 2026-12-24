"""Gauge and transport tests for the simultaneous seventh-vector correction."""

import sys
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import prepare  # noqa: E402
import transport as tr  # noqa: E402


def pure():
    H = tr.rows()
    H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})
    for q, cy in [(22, ()), (20, (2,))]:
        S = tr.generators(q, 7)
        assert not (tr.targets(H, 7, cy) & S)
        W = {v for w in S for v in tr.append(w, cy, 7)}
        for v in W:
            tr.high(7, v)
        print("pure generators", q, len(S), "including current", len(W))
    # All arrows at the last two rows of the two-copy resolution.
    for h in (6, 7):
        for count in range(4):
            terms = [
                (29 - h - 2 * count - 2 * r, count - r, r)
                for r in range(count + 1)
                if 29 - h - 2 * count - 2 * r >= 19
            ]
            print("two copies", h, count, terms)
            if h == 7 and count >= 2 or count >= 3:
                assert not terms


def spin():
    counts = run_path(str(prepare.paths / "spin-ten" / "endpoint.py"))["counts"]
    for q in (17, 18):
        normalized = []
        discarded = Counter()
        for x, b, c, s, r in counts(q):
            if x == 0 and (b + c) % 2:
                normalized.append(2 * (s + r) + b + c)
        for x, b, c, s, r in counts(q + 1):
            m = x + b + c
            for order in range(m - 6):
                if (m - order) % 2:
                    discarded[2 * (s + r) + m + order] += 1
        print(
            "ambient",
            q,
            "normal",
            sorted(set(normalized)),
            "discarded in next degree",
            sorted(discarded.items()),
        )
        assert max(normalized + list(discarded), default=0) < 17
    for new in range(6):
        for m, a in product(range(23), range(12)):
            if 2 * a + m < 17:
                assert a + (m + 5 - new) // 2 < 11

    # At q=18 the first-family comparison is at h=7, determinant eleven.
    # For the extra eighth-vector test the same function accepts h=8.
    first = run_path(str(prepare.paths / "spin-eleven" / "first.py"))
    for h in (7, 8):
        missed = set()
        for f in (-1, 1, 3, 5):
            for (s, r), ws in sorted(first["supports"](f, h).items()):
                left = first["test"](h, s, r, ws)
                print("spin", h, f, s, r, len(ws), len(left))
                if left:
                    assert h == 8 and not s and not r
                    missed.update(map(first["complementary"], left))
        if h == 8:
            assert len(missed) == 8
            assert all(w[0] <= 10 and w[2] >= 5 and w[4] == 4 for w in missed)
            print("two marks", sorted(missed))
        else:
            assert not missed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    pure()
    spin()

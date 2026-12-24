"""Four closed two-form currents at determinant thirteen. Use only one active label."""

import argparse
import sys
from collections import Counter
from pathlib import Path

odd = (Path(__file__).resolve().parent.parent / "twelve").resolve().parents[2] / "odd"
sys.path[:0] = [str(odd / "sextic"), str(odd / "quartic")]


def targets(h):
    if h == 3:
        yield (10, 9, 9, 8, 8)
        yield (9, 9, 9, 8, 8)
        yield (9, 9, 9, 9, 8)
    else:
        assert h == 4
        yield (10, 10, 10, 8, 8)
        yield (10, 9, 9, 9, 9)


def allowed(w, target):
    # Three further labels, each a nonempty horizontal strip and one box.
    return (
        all(x <= y for x, y in zip(w, target))
        and sum(target) - sum(w) >= 6
        and sum(max(0, target[i + 3] - w[i]) for i in range(2)) <= 3
    )


def rebuild(prime):
    import algebra
    import replay

    algebra.P = prime
    import marked

    kk, mm = replay.quadratic(False)
    for h in (3, 4):
        total = Counter()
        for m in range(1, max(10 - v[-1] for v in kk[h]) + 1):
            middle = Counter()
            for v, n in kk[h].items():
                for w, a in marked.product(v, m).items():
                    if any(allowed(w, target) for target in targets(h)):
                        middle[w] += a * n
            if not middle:
                continue
            counts = Counter()
            for w, n in sorted(middle.items()):
                assert sum(w) == h + m + 1
                b = marked.make(w, kk[h - 1], kk[h], mm[h])
                c = marked.make(w, kk[h], kk[h + 1], mm[h + 1])
                assert n == b.nrows() == c.ncols() and not (c * b).rank()
                i, r = b.rank(), c.rank()
                assert i + r == n, (h, m, w, n, i, r)
                counts.update({"blocks": 1, "incoming": i, "middle": n, "outgoing": r})
            print(
                "label",
                h,
                m,
                counts["blocks"],
                counts["incoming"],
                counts["middle"],
                counts["outgoing"],
            )
            total.update(counts)
            marked.basis.cache_clear()
        print(
            "total",
            h,
            total["blocks"],
            total["incoming"],
            total["middle"],
            total["outgoing"],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    rebuild(p.parse_args().prime)

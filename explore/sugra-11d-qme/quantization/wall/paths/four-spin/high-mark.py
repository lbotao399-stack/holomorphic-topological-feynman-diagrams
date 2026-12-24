"""The active two-form in the six-vector bracket quotient."""

import argparse
import sys
from collections import Counter
from pathlib import Path


def rebuild(prime):
    here = Path(__file__).resolve().parent
    odd = here.parents[2] / "odd"
    sys.path[:0] = [str(odd / "sextic"), str(odd / "quartic")]
    import algebra
    import replay

    algebra.P = prime
    import marked

    kk, mm = replay.quadratic(False)
    kk[6], mm[6] = algebra.build(6, kk[4], kk[5], mm[5], width=18)
    want = {w for v in kk[6] for w in algebra.channels(v) if w[1] >= 5}
    assert max(w[0] for w in want) <= 9
    kk[7], mm[7] = algebra.build(7, kk[5], kk[6], mm[6], want, width=18)
    for j in (6, 7):
        print("quadratic", j, len(kk[j]), sum(kk[j].values()), len(mm[j]))

    totals = Counter()
    for v, n in kk[6].items():
        for m in range(1, 10 - v[-1]):
            for w, k in marked.product(v, m).items():
                if w[0] <= 9 and w[2] >= 6:
                    totals[w] += n * k

    counts = Counter()
    for w, n in sorted(totals.items()):
        m = sum(w) - 7
        assert m >= 2
        c = marked.make(w, kk[6], kk[7], mm[7])
        assert n == c.ncols() == c.rank(), (w, n, c.ncols(), c.rank())
        counts[m] += n
    print("weights", len(totals))
    for m, n in sorted(counts.items()):
        print("injective", m, n)
    print("rank", sum(counts.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    rebuild(args.parse_args().prime)

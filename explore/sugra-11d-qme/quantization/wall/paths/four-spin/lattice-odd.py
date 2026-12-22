"""Odd spatial degrees of the first-jet lattice. Run beside lattice.py."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
import runpy

lattice = runpy.run_path(str(Path(__file__).with_name("lattice.py")))
rank = lattice["rank"]
mats = lattice["mats"]
pnum = lattice["pnum"]
cnum = lattice["cnum"]


def analyze(mu):
    rows = []
    assoc = defaultdict(list)
    for c, r, ids, p in mats(mu):
        if c == -1:
            break
        rows.append(r)
        assoc[c].append(r)
    vector = {
        j: cnum(u) for u, h in ids.items() for j in range(h, h + 17 - 2 * pnum(u))
    }
    filt = {
        c: rank({j: v for j, v in r.items() if vector[j] == c} for r in x)
        for c, x in assoc.items()
    }
    assert all(all(vector[j] >= c for j in r) for c, x in assoc.items() for r in x)
    R = rank(rows)
    assert R - sum(filt.values()) == (3 if mu == (2, 2, 2, 2, 1) else 0)
    if ids:
        print(
            "weight",
            mu,
            "words",
            len(ids),
            "section columns",
            p,
            "rank",
            R,
            "graded ranks",
            sorted(filt.items()),
        )
    return len(ids), p, R


if __name__ == "__main__":
    assert __debug__
    for q in (3, 5, 7, 9):
        sums = [0, 0, 0]
        for w in combinations(range(q + 5), 5):
            mu = tuple(reversed([v - j for j, v in enumerate(w)]))
            if sum(mu) == q and mu[0] <= q // 2:
                sums = [u + v for u, v in zip(sums, analyze(mu))]
        print("degree", q, "totals", tuple(sums))

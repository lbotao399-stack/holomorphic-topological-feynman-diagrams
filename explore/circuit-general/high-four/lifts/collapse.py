"""Push each parent numerator to primitive scalar powers with exact integer weights."""

from collections import defaultdict
from math import factorial, prod
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from chart import HERE, require, system, frame, point
from frames import get_row
from minor import path_of
from tails import chain_indices


def cases():
    groups = defaultdict(list)
    for line in gzip.open(HERE / "frames.jsonl.gz"):
        D, index, sk, base, seed, owner, factor, _ = json.loads(line)
        counts = tuple(owner.count(i) for i in range(sum(base)))
        groups[sk, tuple(base), seed].append((D, index, counts, factor))
    return groups


def collect(folder, key, targets):
    sk, base, seed = key
    parent = get_row(sk, base)
    chains = chain_indices(parent)
    n = sum(base)
    suffix = n == 21
    with gzip.open(path_of(folder, sk, base)) as f:
        s, terms = json.load(f)
    require(s == seed, "Seed")
    b = np.array([r[0] for r in terms], dtype=np.int64)
    c = np.array([r[1] for r in terms], dtype=np.int64)
    del terms
    require(b.shape == (len(c), n) and b.min() >= 0 and np.all(b.sum(axis=1) == 15), "Degree")
    totals = np.column_stack([b[:, ids].sum(axis=1) for ids in chains])
    require(totals.max() <= 3, "Chain degree")
    # Independent polynomial evaluation in original edge coordinates.
    t = [1 + (i * 13 + 5) % 23 for i in range(n)]
    z = t.copy()
    if suffix:
        for ids in chains:
            for i, j in reversed(list(zip(ids, ids[1:]))):
                z[i] += z[j]
    expected = point(system(parent, frame(n // 4, sk, seed)), t)
    got = sum(int(a) * prod(x**j for x, j in zip(z, r)) for r, a in zip(b.tolist(), c))
    require(got == expected, "Independent parent cofactor")
    encoded = totals @ (4 ** np.arange(len(chains)))
    codes, group, counts = np.unique(encoded, return_inverse=True, return_counts=True)
    group = group.ravel()
    shifts = [[(int(h) >> (2 * i)) & 3 for i in range(len(chains))] for h in codes]
    # No machine overflow. At most 15 nontrivial rising-factor steps.
    # The suffix case instead uses disjoint integral multinomial factors.
    require(max(abs(int(c.min())), abs(int(c.max()))) < 2**47, "Coefficient range")
    if suffix:
        mult = np.ones_like(c)
        factorials = np.array([factorial(i) for i in range(8)], dtype=np.int64)
        for j, ids in enumerate(chains):
            m = np.ones_like(c)
            v = np.zeros_like(c)
            for i in reversed(ids[1:]):
                v += b[:, i] + 1
                m *= v
            f = factorials[totals[:, j] + len(ids) - 1]
            require(np.all(f % m == 0), "Nested beta integer")
            w = f // m
            require(int(w.max()) * int(mult.max()) < 2**63, "Suffix product range")
            mult *= w
    table = np.array([[0] * 4] + [[prod(range(a, a + i)) for i in range(4)] for a in range(1, 4)])
    out = []
    for D, index, a, factor in targets:
        require(min(a) > 0 and max(a) <= 3 and (not suffix or max(a) == 1), "Split sizes")
        if not suffix:
            mult = np.ones_like(c)
            for i, k in enumerate(a):
                mult *= table[k, b[:, i]]
        require(
            int(mult.max()) * int(abs(c).max()) * int(counts.max()) < 2**63, "Accumulator range"
        )
        acc = np.zeros(len(codes), dtype=np.int64)
        np.add.at(acc, group, c * mult)
        lengths = [sum(a[i] for i in ids) for ids in chains]
        terms = [
            [tuple(l + h for l, h in zip(lengths, r)), factor * int(k)]
            for k, r in zip(acc, shifts)
            if k
        ]
        require(all(sum(p) == 4 * (D + 4) and max(p) < D + 4 for p, k in terms), "Total powers")
        out.append([D, index, terms])
    return [sk, base, seed, len(c), len(codes), out]


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    for key, targets in sorted(cases().items()):
        sk, ls, seed = key
        if len(sys.argv) > 2 and sk != int(sys.argv[2]):
            continue
        dest = path_of(folder / "reduced", sk, ls)
        dest.parent.mkdir(exist_ok=True)
        if dest.exists():
            continue
        data = collect(folder, key, targets)
        print(key, data[3:5], len(targets), flush=True)
        tmp = dest.with_suffix(".part")
        with gzip.open(tmp, "wt", compresslevel=2) as f:
            json.dump(data, f, separators=(",", ":"))
        tmp.replace(dest)

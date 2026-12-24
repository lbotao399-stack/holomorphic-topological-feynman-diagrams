"""First nonzero generic toric profiles on the invertible pencil."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

prior = run_path(str(Path(__file__).with_name("generic-seventeen.py")))
partitions = prior["partitions"]
add = prior["add"]


@cache
def cubic(r, m, h=1):
    """Cubic first derivative, allowing every shorter charged coefficient."""
    modes, weights, charges, occupied = prior["support"](3, r)
    splits = prior["split_table"](modes)
    columns = [[], []]
    for word in occupied:
        if sum(word) > m + 1:
            continue
        indices = [i for i, k in enumerate(word) if k]
        if len(indices) < h + 1:
            continue
        toric = all(not charges[i] for i in indices)
        if toric and sum(word) < m:
            continue
        bracket = prior["terms"](word, indices, h + 1, weights, splits)
        parameter = prior["linear"](word, indices, h + 1, weights, modes, 0)
        for row, (_, coeff) in zip(bracket, parameter, strict=True):
            row.update(coeff)
            columns[int(toric and sum(word) == m)].append(row)
    pivots = {}
    ranks = []
    for block in columns:
        for row in block:
            add(pivots, row)
        ranks.append(len(pivots))
    print("Cubic h R m columns ranks", h, r, m, *map(len, columns), *ranks)
    assert ranks[1] - ranks[0] == len(columns[1]) > 0


@cache
def first(r, h, m):
    return prior["repeated"](r, h, m)


def profiles(t):
    cases = defaultdict(set)
    for h in range(1, t // 2):
        for r in range(1, t // 2 + 1):
            for m in range(h + 1, r + 1 - comb(h + 1, 2)):
                base = t - 2 * r - 2 * h + m - 6
                if h == 1 and r > 2 * m - 1:
                    base -= 6
                if base < 6:
                    continue
                if (r - m) % 2 and (h != 1 or m < 3) and base >= 9:
                    first(r, h, m)
                if h == 1 and (r, m) in {(4, 3), (5, 3), (5, 4)}:
                    cubic(r, m)
                    base -= 6
                for seq in partitions(r, m):
                    # A placement of minimum sum omits the largest occupied index.
                    for odd in combinations(sorted(set(seq))[:-1], h):
                        v = max(2, r + m - 2 * sum(i + 1 for i in odd))
                        v += (r - m - v) % 2
                        for s in range((base - 3 * v) // 3 + 1):
                            if (t - r - s) % 2 or base - 3 * (v + s) == 1:
                                continue
                            cases[h, r, s].add((m, v, base - 3 * (v + s)))
    return dict(cases)


def main():
    former = {
        (1, 3): range(3),
        (1, 4): range(2),
        (1, 5): range(3),
        (1, 6): range(2),
        (1, 7): range(1),
        (2, 6): range(2),
        (2, 7): range(3),
        (2, 8): range(2),
        (2, 9): range(1),
        (2, 10): range(2),
        (2, 11): range(1),
        (2, 13): range(1),
    }
    known = {(h, r, s) for (h, r), vals in former.items() for s in vals}
    extra = {(3, 11, 0), (1, 8, 1), (1, 9, 0), (1, 10, 1), (1, 7, 2), (1, 6, 3)}
    sizes = Counter()
    for r in range(1, 21):
        for h in range(1, 6):
            for m in range(h + 1, r + 1 - comb(h + 1, 2)):
                if (
                    (r - m) % 2
                    and 41 - 2 * r - 2 * h + m >= 9
                    and not (h == 1 and m >= 3)
                ):
                    sizes[r, h, m] = first(r, h, m)
    print(
        "Repeated systems total columns maximum",
        len(sizes),
        sum(sizes.values()),
        max(sizes.values()),
    )
    assert (len(sizes), sum(sizes.values()), max(sizes.values())) == (73, 3656, 336)
    for t in (35, 37, 39, 41):
        d = profiles(t)
        needed = set(d) - known
        print("T cutoff plane weight", t, 5 * t + 50, 2 * (t - 3))
        print("New h R s and (length, multiplicity, residual degree)")
        for key in sorted(needed):
            print(*key, sorted(d[key]))
        rest = needed - extra - {(1, 4, 3)}
        assert all(
            h >= 2 or r == 3 or (t == 41 and (h, r, s) == (1, 4, 5)) for h, r, s in rest
        )
        if t == 35:
            assert not any(h >= 2 for h, r, s in rest)
    assert first.cache_info().currsize == len(sizes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()

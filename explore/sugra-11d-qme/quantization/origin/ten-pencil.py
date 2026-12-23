"""Frame enumeration and integral elementary divisors on the order-ten pencil charts."""

import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add, linear, nilpotent, rows_for, words
from resonances import check, dimensions, split_table, support, terms


def special_jets(n, signature):
    # The stacked map at N=2 is Z(v) over the differential.
    # v has grade two. Keeping all charges matters beyond the first fibre.
    r, h = 6, 2
    modes, weights, _charges, balanced = support(n, r)
    dims, _toric, ranks = dimensions(n, r, h + 1)
    blocks = split_table(modes)
    if n == 2:
        source = words(modes, weights, r, h, nonnegative=False)
    else:
        source = ((0, occ, [i for i, k in enumerate(occ) if k]) for occ in balanced)
    columns = []
    for grade, occ, indices in source:
        if len(indices) < h:
            continue
        d = terms(occ, indices, h, weights, blocks)
        down = linear(occ, indices, h, weights, modes, 1 if n == 2 else 0)
        up = linear(occ, indices, h, weights, modes, -1) if n == 2 else None
        for vec, (lower, dlower) in zip(d, down, strict=True):
            if n == 2:
                raise_op, draise = next(up)
            else:
                lower, raise_op, draise = {}, {}, {}
            zero = rows_for(raise_op, draise, vec)
            one = rows_for(lower, dlower, {})
            columns.append((grade, zero, one))
    # Exact rational rank after each new coefficient in the local parameter.
    # Descending powers make previous stages the bottom ideals at the last stage.
    action = len(columns) - sum(dims[h].values())
    print(
        "N",
        n,
        "columns",
        len(columns),
        "linear rank",
        action,
        "generic",
        ranks[h],
        flush=True,
    )
    rows = defaultdict(dict)
    for p in range(1, len(signature) + 1):
        for grade, zero, one in columns:
            col = Counter({(k[0], p, *k[1:]): v for k, v in zero.items()})
            if p > 1:
                col.update({(k[0], p - 1, *k[1:]): v for k, v in one.items()})
            add(rows[grade - 2 * p if n == 2 else 0], col)
        act = sum(k[0] for row in rows.values() for k in row)
        assert act == p * action
        rank = sum(len(row) for row in rows.values()) - act
        loss = p * ranks[h] - rank
        print("mod v^", p, "rank", rank, "loss", loss, flush=True)
        assert loss == signature[p - 1]


def enumerate_cases():
    frames = {sum(u) for d in range(5) for u in combinations((3, 5, 7, 9), d)}
    tests = {(2, 9), (2, 10), (3, 11), (6, 9)}
    output = set()
    for r, n in tests:
        for N in range(2, r + 3):
            weights = [
                d - 2
                for d in range(3, 2 * r + 3)
                for i in range(d + 1)
                if (2 * i - d) % N == 0
            ]
            for h in range(2 * r):
                if len(weights) < h + 1 or sum(weights[: h + 1]) > 2 * r:
                    break
                a = 6 + 2 * r - h - n
                if a in frames:
                    output.add((r, n, h, a))
    print("T 17 possible R n h a", sorted(output))
    assert output == {
        (2, 9, 1, 0),
        (2, 10, 0, 0),
        (3, 11, 1, 0),
        (6, 9, 0, 9),
        (6, 9, 1, 8),
        (6, 9, 2, 7),
        (6, 9, 4, 5),
    }
    for m in range(1, 7):
        assert 17 - 12 + 3 - 2 * m < (6 if m == 6 else 12)


def main():
    enumerate_cases()
    for r, h in ((2, 1), (3, 1), (6, 1)):
        nilpotent(r, h)
        for n in range(3, r + 3):
            assert len(set(check(n, r, h))) == 1
    for n in range(2, 9):
        assert len(set(check(n, 6, 4))) == 1
    for n in range(5, 9):
        assert len(set(check(n, 6, 2))) == 1
    special_jets(2, [2, 2])
    special_jets(3, [1, 2, 2])
    special_jets(4, [1, 1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()

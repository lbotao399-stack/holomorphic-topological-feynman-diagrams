"""Sextic point-transport ranks at determinant six."""

import argparse
import sys
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

here = Path(__file__).resolve().parent


def quadratic(exact, ref=None):
    import algebra as a

    a.EXACT = exact
    a.channels.cache_clear()
    a.rel = a.relations()
    one = (2, 0, 0, 0, -1)
    kk = {0: {a.zero: 1}, 1: {one: 1}}
    mm = {1: {(a.zero, one, 0): [[1]]}}
    for j in range(2, 6):
        kk[j], mm[j] = a.build(j, kk[j - 2], kk[j - 1], mm[j - 1], width=18)
        if exact:
            assert kk[j] == ref[0][j] and set(mm[j]) == set(ref[1][j])
            for k, m in mm[j].items():
                assert [[a.mod(x) for x in v] for v in m] == ref[1][j][k]
        print(
            "rational" if exact else "quadratic",
            j,
            len(kk[j]),
            sum(kk[j].values()),
            len(mm[j]),
        )
    return kk, mm


def rebuild(quartic, prime):
    sys.path[:0] = [str(here), str(quartic)]
    import algebra as a

    # Select the field before importing transport, which reads P by value.
    # quadratic() also rebuilds the relations before the first product.
    a.P = prime
    from transport import Labelled

    base = quadratic(False)
    quadratic(True, base)
    a.EXACT = False
    a.channels.cache_clear()
    a.rel = a.relations()
    Labelled(3, (6,) * 5, 5).step(base)
    Labelled(4, (6, 6, 6, 6, 5), 5).step(base)


def check(records):
    counts = {}
    carried = {}
    rows = {}
    for line in records.splitlines():
        t = line.split()
        if t[0] not in ("stage", "module"):
            continue
        degree = int(t[1])
        path = tuple(map(int, t[2].split(",")))
        key = degree, path
        if t[0] == "stage":
            assert key not in rows and all(i > 0 for i in path)
            groups, n, i, r, k = map(int, t[3:])
            assert groups > 0 and n == i + r + k and min(i, r, k) >= 0
            rows[key] = k
            prev = degree, path[:-1]
            sizes = counts.setdefault(prev, [0, 0, 0])
            sizes[0] += 1
            sizes[1] += n
            sizes[2] += k
        else:
            assert key not in carried and len(t) == 3 + degree + 2
            carried[key] = int(t[3 + degree])
    assert carried == {key: k for key, k in rows.items() if k}
    assert set(carried) == {k for k in counts if k[1]}
    assert counts == {
        (3, ()): [9, 3057, 80],
        (3, (1,)): [9, 6261, 27],
        (3, (2,)): [1, 1, 0],
        (3, (1, 1)): [5, 191, 0],
        (4, ()): [10, 15493, 308],
        (4, (1,)): [10, 48535, 728],
        (4, (2,)): [7, 235, 1],
        (4, (3,)): [4, 20, 0],
        (4, (4,)): [4, 45, 0],
        (4, (1, 1)): [9, 21054, 0],
        (4, (1, 2)): [5, 361, 0],
        (4, (1, 4)): [4, 4, 0],
        (4, (2, 1)): [3, 3, 0],
    }
    for h in (3, 4):
        print("Vector degree", h, "stages", sum(i == h for i, _ in rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--check", action="store_true", help="Check the transcript sums only"
    )
    p.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    args = p.parse_args()
    saved = (here / "rank.log").read_text()
    if not args.check:
        output = StringIO()
        with redirect_stdout(output):
            rebuild(here.parent / "quartic", args.prime)
        assert output.getvalue() == saved
    check(saved)

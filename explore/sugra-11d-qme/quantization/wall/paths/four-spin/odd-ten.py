"""Odd determinant-ten source. Test all spatial types and two free row ranks."""

import sys
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

import flint

base = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parent
)
del sys.argv[1:]
sys.path.insert(0, str(base.parent / "twelve"))
import prepare  # noqa: E402
import transport as tr  # noqa: E402

assert prepare.paths == base.parent


def missing_row(singles):
    # The missed row j does not occur among the exterior variables.
    # Keep one empty i row or two rows i each containing one variable.
    # Other rows are spectators.
    colors = tuple(range(3))
    sym = tuple(combinations_with_replacement(colors, 2))
    rows = defaultdict(Counter)
    n = 0
    for word in product(sym, repeat=singles):
        for b, g in product(colors, repeat=2):
            if b == g == 2:
                continue
            expansion = [(b, g, 1)]
            if b == g:
                expansion.append((2, 2, -1))
            for h, k, sign in expansion:
                for i, t in product(range(max(1, singles)), colors):
                    if t == h:
                        continue
                    wedge = tuple(sorted((k, t)))
                    old = (word[i],) if singles else ()
                    if wedge in old:
                        continue
                    # The fixed sign for reordering the distinct rows is immaterial.
                    flip = (t > h) + sum(z < wedge for z in old)
                    key = (
                        i,
                        tuple(sorted((h, t))),
                        tuple(sorted(old + (wedge,))),
                        word[:i] + word[i + 1 :],
                    )
                    rows[key][n] += sign * (-1) ** flip
            n += 1
    matrix = flint.fmpz_mat(len(rows), n)
    for i, row in enumerate(rows.values()):
        for j, val in row.items():
            matrix[i, j] = val
    rank = matrix.rank()
    assert rank == n
    print("rows", singles, "equations", len(rows), "unknowns", n, "rational rank", rank)


def support():
    tr.dual = lambda x: tuple(10 - y for y in reversed(x))
    H = tr.rows()
    H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})
    point = run_path(str(prepare.paths / "pure-nine" / "pure.py"))["point"]
    assert max(x[0] for x in point(16)) <= 5
    totals = Counter()
    need = []
    strict = Counter()
    for h in range(8):
        for r in range((10 - h) // 4 + 1):
            for s in range((10 - h - 4 * r) // 2 + 1):
                q = 24 - h - 2 * s - 4 * r
                if q >= 23:
                    assert not s + r
                    assert min(sum(t) for t in tr.targets(H, h, ())) > 2 * q - 14
                    continue
                S = set(point(q))
                totals[h] += 1
                cy = (2,) * s + (4,) * r
                W = tr.targets(H, h, cy) & S
                if W:
                    assert h <= 2 and s and not r and max(w[0] for w in W) < 10
                    need.append((h, s, sorted(W)))
                if h >= 6:
                    for w in S:
                        for v in tr.append(w, cy, h):
                            x = tr.dual(v)
                            pos = sum(max(0, z) for z in x)
                            if sum(x) < h or pos - sum(x) > h:
                                continue
                            strict[h] += 1
                            a, b, c, d, e = x
                            assert a <= 10
                            if h == 6:
                                assert d >= 3 or e >= 2 or b >= 5 and pos >= 13
                            if h == 7:
                                assert e >= 3 or c >= 5
    print("positions by degree", sorted(totals.items()))
    print("strict weights counted with support multiplicity", sorted(strict.items()))
    print("rank-four contraction", need)
    assert [(h, s) for h, s, W in need] == [(0, 5), (1, 4), (2, 4)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    missing_row(0)
    missing_row(2)
    support()

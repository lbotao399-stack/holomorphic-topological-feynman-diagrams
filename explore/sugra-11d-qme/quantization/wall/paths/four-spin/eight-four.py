"""Ten skew inputs at determinant nine, with eight positive vectors."""

import runpy
import sys
from contextlib import chdir
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory


def transport(root):
    sys.path.insert(0, str(root / "wall" / "paths" / "twelve"))
    import prepare

    assert prepare.root == root
    import build
    from transport import marked, modules, rows

    with TemporaryDirectory() as tmp, chdir(tmp):
        build.reconstruct()
        kk, mm = modules()
    higher = rows()[5] | {(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)}
    assert all(w[1] <= 2 for w in higher if sum(w) > 5)
    assert all(w[2] <= 3 for w in higher)
    assert not marked(kk, mm, 6, 12, lambda w: w[2] >= 4)
    terms = {w: n for w, n in kk[6].items() if w[2] >= 4}
    assert terms == {(4, 4, 4, 0, -6): 1, (4, 4, 4, -3, -3): 1}
    print("quadratic exceptions", sorted(terms.items()))


def support(root):
    prior = runpy.run_path(str(root / "wall" / "paths" / "four-spin" / "six-free.py"))
    sectors = prior["sectors"]
    potentials = prior["potentials"]
    shapes = prior["shapes"]
    upper = prior["upper"]
    exceptional = []
    for q, s, r in sectors(10):
        for v in shapes(q):
            for w in potentials(v, s, r):
                if upper(w, s + r, 2) < 5 or q <= 6:
                    continue
                if q == 10:
                    assert not s + r and v == (5, 5, 0, 0, 0)
                    exceptional.append(v)
                else:
                    assert q == 8 and s == 1 and v[0] == 4
    assert exceptional == [(5, 5, 0, 0, 0)]
    print("raw ten", exceptional)
    for q, s, r in sectors(11):
        if q < 9:
            continue
        # Three words of odd length, each using at least three letters.
        for v in shapes(q):
            if v[0] > 3 + (q - 9) // 2:
                continue
            for w in potentials(v, s, r):
                assert upper(w, s + r, 2) <= 4
    print("no non-torsion section")
    keep = set()
    for q, s, r in sectors(11):
        for a, b in product(range(4), range(3)):
            if a + b < 2 or (a + b) % 2 or 1 + 3 * a + 5 * b != q:
                continue
            for v in shapes(q - 1):
                if v[0] > a + b:
                    continue
                for w in potentials(v, s, r):
                    if upper(w, s + r + 1, 2) >= 5:
                        keep.add((a, b, s, r))
    assert keep == {(2, 0, 2, 0), (2, 0, 0, 1), (1, 1, 1, 0)}
    print("torsion", sorted(keep))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    root = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) == 2
        else Path(__file__).resolve().parents[3]
    )
    del sys.argv[1:]
    support(root)
    transport(root)

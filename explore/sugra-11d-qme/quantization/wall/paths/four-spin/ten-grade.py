"""Local four-spinor grades at determinant ten. Rational products and ranks mod 1009."""

from collections import Counter
from contextlib import chdir
from functools import cache
from itertools import pairwise, product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twelve"))
import prepare  # noqa: F401
import build
import transport as tr
from hooks import vert
from marked import basis, make, product as hook


def dual(w):
    return tuple(10 - v for v in w[::-1])


assert __debug__
tr.dual = dual
H = tr.rows()
H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})


@cache
def columns(parts):
    if not parts:
        return {(0,) * 5}
    return {z for w in columns(parts[:-1]) for z in vert(w, parts[-1])}


@cache
def free(q, local):
    weights = set()
    for x in range(6 if local else 1):
        for n5 in range(min(3, q // 5) + 1):
            for n4 in range(q // 4 + 1):
                for n3 in range(q // 3 + 1):
                    v = q - x - 3 * n3 - 4 * n4 - 5 * n5
                    if v < 0 or v % 2:
                        continue
                    if q % 2 and n3 + n5 < (2 if local else 3):
                        continue
                    if local and x + n3 + n4 + n5 + v // 2 < 7:
                        continue
                    parts = ((x,) if x else ()) + (2,) * (v // 2)
                    parts += (3,) * n3 + (4,) * n4 + (5,) * n5
                    weights.update(columns(tuple(sorted(parts))))
    return weights


def high(h, v):
    a, b, c, d, e = dual(v)
    assert a <= 10
    size = sum(dual(v))
    positive = sum(max(0, i) for i in dual(v))
    if size < h or positive - size > h:
        return
    if h == 6:
        assert e >= 2 or d >= 3 or b >= 5 and positive >= 13
    else:
        assert h == 7 and (e >= 3 or c >= 5 or b >= 6 and c == 4)


def candidates():
    tests = {}
    for h in range(8):
        q = 21 - h
        count = 0
        for r in range(q // 4 + 1):
            for s in range((q - 4 * r) // 2 + 1):
                n = q - 2 * s - 4 * r
                W = free(n, False) & free(n, True)
                if not W:
                    continue
                assert n >= 10
                count += len(W)
                cy = (2,) * s + (4,) * r
                U = tr.targets(H, h, cy) & W
                if h >= 6:
                    for w in W:
                        for v in tr.append(w, cy, h):
                            high(h, v)
                if not U:
                    continue
                assert s
                if not r and h <= 2:
                    assert max(w[0] for w in U) < 10
                    print("point", h, n, s, len(U), max(w[0] for w in U))
                    continue
                nonquadratic = dict(H)
                nonquadratic[h] = {x for x in H[h] if sum(x) != h}
                assert not U & tr.targets(nonquadratic, h, cy)
                tests[h, n, s, r] = U
        print("support", h, count, flush=True)
    assert {k: len(u) for k, u in tests.items()} == {
        (1, 10, 3, 1): 5,
        (3, 12, 3, 0): 2,
        (3, 10, 4, 0): 10,
        (5, 10, 3, 0): 3,
    }
    return tests


@cache
def late(w, cy, h):
    if not cy:
        return {w}
    return {
        u
        for v in vert(w, cy[0] - 1)
        for a in product(
            range(v[0], 11 + h), *(range(b, c + 1) for c, b in pairwise(v))
        )
        if v != a
        for u in late(a, cy[1:], h)
    }


def action(kk, mm, key, W):
    h, n, s, r = key
    rest = (2,) * (s - 1) + (4,) * r
    U = {dual(v) for w in W for v in late(w, rest, h)}
    totals = Counter()
    # T_m has m momentum indices and one potential index.
    for m in range(1, max(w[0] for w in U) - min(v[-1] for v in kk[h]) + 1):
        for w in sorted({w for v in kk[h] for w in hook(v, m)} & U):
            middle = sum(k * hook(v, m).get(w, 0) for v, k in kk[h].items())
            b = make(w, kk[h - 1], kk[h], mm[h])
            c = make(w, kk[h], kk[h + 1], mm[h + 1])
            assert sum(w) == h + m + 1
            assert b.nrows() == c.ncols() == middle and not (c * b).rank()
            i, j = b.rank(), c.rank()
            assert i + j == middle
            totals.update(dict(weights=1, incoming=i, middle=middle, outgoing=j))
    print(
        "active",
        *key,
        len(W),
        *(totals[k] for k in ("weights", "incoming", "middle", "outgoing")),
        flush=True,
    )
    basis.cache_clear()
    late.cache_clear()


if __name__ == "__main__":
    tests = candidates()
    with TemporaryDirectory() as tmp, chdir(tmp):
        build.reconstruct()
        kk, mm = tr.modules()
        for key, W in sorted(tests.items()):
            action(kk, mm, key, W)

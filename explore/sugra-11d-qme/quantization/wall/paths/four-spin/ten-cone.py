"""Four ordered spinors at determinant ten. Full one-tail support and current test."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, pairwise, product
from pathlib import Path
from runpy import run_path
import sys

assert __debug__
here = Path(__file__).resolve().parent
prime = int(sys.argv.pop()) if len(sys.argv) > 1 else 1009
assert prime in (1009, 1013)
sys.path.insert(0, str(here.parent / "twelve"))
import prepare  # noqa: E402
import algebra as algebra  # noqa: E402

algebra.P = prime
import transport as tr  # noqa: E402
from hooks import vert  # noqa: E402
from marked import basis, make, product as hook  # noqa: E402

bounds = run_path(str(here / "transport.py"))["bounds"]
quadratic = run_path(str(prepare.root / "odd" / "sextic" / "replay.py"))["quadratic"]
tr.dual = lambda w: tuple(10 - x for x in w[::-1])
H = tr.rows()


@cache
def columns(shape, lengths):
    if not lengths:
        return {shape}
    return {v for w in columns(shape, lengths[:-1]) for v in vert(w, lengths[-1])}


@cache
def parts(size, count):
    return tuple(
        t for t in combinations_with_replacement(range(2, 6), count) if sum(t) == size
    )


def attach(profile, qc):
    _, _, _, n, E, M, _, _, y, V, _, _, _, _, _, a, _ = profile
    for lengths in parts(M + E - qc, M):
        cols = tuple(sorted(i for i in lengths + (n, y) if i))
        for v in columns(a, cols):
            for x in product(
                range(v[0], v[0] + V + 1),
                *(range(b, min(c, b + V) + 1) for c, b in pairwise(v)),
            ):
                if sum(x) == sum(v) + V:
                    yield x


def high(v, h):
    a, b, c, d, e = tr.dual(v)
    p = sum(max(x, 0) for x in (a, b, c, d, e))
    total = a + b + c + d + e
    if total < h or p - total > h:
        return False
    assert a <= 10
    if h == 6:
        return not (d >= 3 or e >= 2 or b >= 5 and p >= 13)
    assert h == 7
    return not (e >= 3 or c >= 5 or b >= 6 and c >= 4)


@cache
def allowed(h):
    types = {v for v in tr.targets(H, h, ()) if v[-1] >= 0}
    if h >= 6:
        for w in combinations_with_replacement(range(11 + h), 5):
            if high(w[::-1], h):
                types.add(w[::-1])
    return types


@cache
def passive(h, s, r):
    if not s + r:
        return allowed(h)
    previous = passive(h, s - 1, r) if s else passive(h, 0, r - 1)
    return {v for w in previous for v in tr.previous(w, 2 if s else 4)}


def one_axis(v, w):
    return (
        v != w
        and all(i <= j for i, j in zip(w, v))
        and all(i >= j for i, j in zip(w, v[1:]))
    )


def test(h):
    lower = tuple(map(min, zip(*allowed(h))))
    print("vectors", h, len(allowed(h)), *lower, flush=True)
    q = 20 - h
    totals = Counter()
    for qc in range(0, 13 - h, 2):
        for r in range(qc // 4 + 1):
            s = qc // 2 - 2 * r
            U = passive(h, s, r)
            W = set()
            # The active case uses the source of a two-term Koszul string.
            for add, axis in ((0, 1), (0, 0), (1, 0)):
                for b, _, x in bounds(s, r, q + add, 10 + h, lower, axis):
                    if (axis and x[3] >= 5) or (not axis and add != (b < 0)):
                        continue
                    totals[add, axis] += 1
                    for w in attach(x, qc):
                        if axis:
                            W.update(v for v in U if one_axis(v, w))
                        elif w in U:
                            W.add(w)
            if not W:
                continue
            assert not r and s >= 2 and h <= 3
            if h == 3:
                assert not W & tr.targets({0: H[0]}, h, (2,) * s)
            if h == 0:
                maximum = max(map(sum, W))
                print("constant", h, s, len(W), maximum, 50 - 2 * s)
                assert maximum < 50 - 2 * s
            else:
                yield (h, s), {tr.dual(w) for w in W}
    print("profiles", h, totals[0, 1], totals[0, 0], totals[1, 0], flush=True)


def compatible(w, targets, r):
    # Before r additional one-box columns and r horizontal strips.
    for t in targets:
        if any(i > j for i, j in zip(w, t)) or sum(t) - sum(w) < 2 * r:
            continue
        if sum(max(0, t[i + r] - w[i]) for i in range(5 - r)) <= r:
            return True
    return False


def active(kk, mm, h, s, targets):
    totals = Counter()
    for m in range(1, 11 + h):
        terms = Counter()
        for v, n in kk[h].items():
            for w, k in hook(v, m).items():
                if compatible(w, targets, s - 1):
                    terms[w] += n * k
        for w, n in sorted(terms.items()):
            b = make(w, kk[h - 1], kk[h], mm[h])
            c = make(w, kk[h], kk[h + 1], mm[h + 1])
            assert b.nrows() == n == c.ncols() and not (c * b).rank()
            i, j = b.rank(), c.rank()
            assert n == i + j
            totals.update(dict(weights=1, incoming=i, middle=n, outgoing=j))
    print(
        "current",
        h,
        s,
        len(targets),
        *(totals[k] for k in ("weights", "incoming", "middle", "outgoing")),
        flush=True,
    )
    basis.cache_clear()


if __name__ == "__main__":
    cases = dict(row for h in reversed(range(8)) for row in test(h))
    assert set(cases) == {(1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (3, 3)}
    passive.cache_clear()
    tr.previous.cache_clear()
    columns.cache_clear()
    base = quadratic(False)
    quadratic(True, base)
    algebra.EXACT = False
    algebra.channels.cache_clear()
    algebra.rel = algebra.relations()
    for (h, s), targets in sorted(cases.items()):
        active(*base, h, s, targets)

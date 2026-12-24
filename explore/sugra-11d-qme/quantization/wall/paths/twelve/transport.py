"""Passive spatial types and the single-current transport test."""

from collections import Counter, defaultdict
from functools import cache
from itertools import pairwise, product

from active import K, load_maps, make, productL
from hooks import horizontalstrip, shifted, shrink, support, vert
from marked import make as current_action

from prepare import paths


def rows():
    data = defaultdict(set)
    data[0] = {(0,) * 5}
    data[1] = {(2, 0, 0, 0, -1)}
    for name, fixed in [("passive", None), ("fifth", 5)]:
        for line in (paths / "four-spin" / f"{name}.log").read_text().splitlines():
            if line and line[0].isdigit():
                j, *w, _ = map(int, line.split())
                data[fixed or j].add(tuple(9 - x for x in reversed(w)))
    data[5].update(
        {
            (10, 1, -1, -1, -3),
            (11, -1, -1, -1, -2),
            *((a, 1, -1, -1, -1) for a in range(10, 14)),
        }
    )
    return data


def modules():
    one = (2, 0, 0, 0, -1)
    zero = (0,) * 5
    kk = {0: {zero: 1}, 1: {one: 1}, **{j: K(j) for j in range(2, 7)}}
    mm = {0: {}, 1: {(zero, one, 0): [[1]]}, **{j: load_maps(j) for j in range(2, 7)}}
    return kk, mm


def marked(kk, mm, j, width, accept):
    types = set()
    for v in kk[j - 1]:
        for m in range(3, width + 2 - v[-1]):
            for w in productL(v, m):
                if w[0] <= width and accept(w):
                    types.add(w)
    result = Counter()
    lost = {}
    for w in sorted(types):
        b = make(w, j - 1, kk[j - 2], kk[j - 1], mm[j - 1])
        c = make(w, j, kk[j - 1], kk[j], mm[j])
        assert b.nrows() == c.ncols() and not (c * b).rank()
        i, n, r = b.rank(), b.nrows(), c.rank()
        result.update({"incoming": i, "middle": n, "outgoing": r})
        if n > i + r:
            lost[w] = n - i - r
    print(
        "marked",
        j,
        width,
        len(types),
        result["incoming"],
        result["middle"],
        result["outgoing"],
        sum(lost.values()),
    )
    return lost


def upper(kk, mm, H):
    for j in range(2, 6):
        width = 19 - j
        rest = marked(kk, mm, j, width, lambda w, m=width: w[0] == m)
        if j < 5:
            assert not rest
        else:
            assert rest == {(14, -1, -1, -1, -2): 1, (14, 1, -1, -1, -1): 1}
            H[5].update(rest)
    for width, i, v in [(12, 4, 2), (12, 3, 3), (13, 2, 5)]:
        assert not any(w[0] <= width + 1 and sum(w) > 5 and w[i - 1] >= v for w in H[5])
        assert not any(w[i] >= v for w in kk[6])
        assert not marked(kk, mm, 6, width, lambda w, r=i, bound=v: w[r] >= bound)
    assert all(w[2] < 4 for w in H[5])


def dual(w):
    return tuple(12 - x for x in reversed(w))


@cache
def previous(w, j):
    # Use the hook inside a potential column and at least one momentum.
    return {v for t in shrink(w, j - 1) for v in horizontalstrip(t) if t != v}


def targets(H, h, cy):
    W = {dual(w) for i in (0, 3, 5, 7, 8) if i <= h for w in H.get(h - i, ())}
    for j in cy:
        W = {v for w in W for v in previous(w, j)}
    return W


def generators(q, h):
    S = {w for w in support(q, 12 + h) if min(w) >= 0 and sum(w) >= q}
    if q <= 20:
        S = {w for w in S if w[0] <= 5 and w[4] >= 3}
    if q == 21:
        S = {w for w in S if w[0] <= 7 and w[4] >= 1}
    return S


def append(w, cy, h):
    if not cy:
        yield w
        return
    for v in vert(w, cy[0] - 1):
        for x in product(
            range(v[0], 13 + h), *(range(b, a + 1) for a, b in pairwise(v))
        ):
            if x != v:
                yield from append(x, cy[1:], h)


def high(h, w):
    a, b, c, d, e = dual(w)
    positive = sum(max(v, 0) for v in (a, b, c, d, e))
    if a + b + c + d + e < h or positive - (a + b + c + d + e) > h:
        return
    if h == 6:
        assert a <= 12 and (d >= 3 or e >= 2 or b >= 5 and positive >= 13)
    elif h == 7:
        assert a <= 11 and (e >= 3 or c >= 5) or a <= 12 and e >= 4
    else:
        assert h == 8 and a <= 11 and (e >= 5 or a <= 10 and d >= 5)


def single(kk, mm, h, W):
    totals = Counter()
    keep = set()
    for w in sorted(W):
        y = dual(w)
        m = sum(y) - h - 1
        if m < 1:
            continue
        b = current_action(y, kk[h - 1], kk[h], mm[h])
        c = current_action(y, kk[h], kk[h + 1], mm[h + 1])
        i, n, r = b.rank(), c.ncols(), c.rank()
        assert b.nrows() == n and not (c * b).rank()
        totals.update({"incoming": i, "middle": n, "outgoing": r})
        if n > i + r:
            keep.add(w)
    print(
        "current",
        h,
        totals["incoming"],
        totals["middle"],
        totals["outgoing"],
        len(keep),
    )
    return keep


def test():
    kk, mm = modules()
    H = rows()
    upper(kk, mm, H)
    from active import active

    active.cache_clear()
    productL.cache_clear()
    tests = defaultdict(set)
    for h in reversed(range(9)):
        for four in range((10 - h) // 4 + 1):
            for two in range((10 - h - 4 * four) // 2 + 1):
                q = 29 - h - 2 * two - 4 * four
                cy = (2,) * two + (4,) * four
                W = targets(H, h, cy)
                if q <= 25:
                    S = generators(q, h)
                    W &= S
                if h >= 6:
                    assert not W
                    print("high", h, q, two, four, len(S))
                    for w in S:
                        for v in append(w, cy, h):
                            high(h, v)
                elif not h and not four and two:
                    # Closed two-forms at a point depend only on the constant term.
                    W = {dual((two - j, two - j, j, j, 0)) for j in range(two // 2 + 1)}
                    if q <= 25:
                        W &= S
                    assert all(w[0] <= 12 for w in W)
                elif not h and four == 1 and not two:
                    W &= {dual((1, 1, 1, 1, 0))}
                elif h in (1, 2, 3) and cy == (2,):
                    if h == 3:
                        assert not (targets(H, 0, cy) & S)
                    W = single(kk, mm, h, W)
                elif cy and W and not four:
                    assert 0 < h <= 2 and not four and all(w[0] < 12 for w in W)
                    W = set()
                if W:
                    tests[q].update(W)
                print("support", h, q, two, four, len(W))
                shifted.cache_clear()
                horizontalstrip.cache_clear()
                vert.cache_clear()
                previous.cache_clear()
    print("sizes", sorted((q, len(w)) for q, w in tests.items()))
    return tests

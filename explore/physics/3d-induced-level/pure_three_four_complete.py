"""Full rational pole matrices for the exceptional fourth-order charge ratios."""

from collections import Counter
from functools import cache
from math import comb, perm
from heapq import heappush, heappop
import json

from flint import fmpq
from mixing import cycle
from pure_bound import D as dg, word, plus
from pure_three_rank import scalars, poles, basis, op
from special_fourth import spoke_terms


@cache
def slots(max_terms, n, start=1):
    if n == 0:
        return [()]
    if max_terms == 0:
        return []
    return [
        ((0, i),) + w
        for i in range(start, n + 1)
        for w in slots(max_terms - 1, n - i, i)
    ]


def polar(h, n):
    for kind in (3, 4, 5):
        ghost = kind == 5
        for p in range(0, n):
            for positive in slots(h - int(not ghost), p):
                for d in range(int(ghost), n - p):
                    for x in range(1 + int(kind == 3), n - p - d):
                        for y in range(1 + int(kind == 4), n - p - d - x + 1):
                            for w in scalars(x, y, n - d - p):
                                yield ((0, 0),) * (
                                    h - int(not ghost) - len(positive)
                                ) + positive + w + ((kind, d),)


@cache
def fan4(ds):
    return {k: c[0] for k, c in spoke_terms(ds).items()}


def q4(m, q):
    # Source words have zero or one B_2 and otherwise undifferentiated B.
    # The possible matter endpoints are a scalar (including one pole)
    # and a partner. Each inner spoke consumes a B.
    assert all(d in (0, 2) for i, d in m if i == 0)
    assert m.count((0, 2)) <= 1

    B = Counter(j for i, j in m if i == 0)
    rest = tuple(w for w in m if w[0])
    out = {}
    for j in range(1 + int(B[2] > 0)):
        r = 4 - j
        if B[0] < r:
            continue
        v = cycle((0,) * r + (2,) * j, q)
        word(
            out,
            ((5, 4 + 2 * j),) + ((0, 0),) * (B[0] - r) + ((0, 2),) * (B[2] - j) + rest,
            comb(B[0], r) * fmpq(v.numerator, v.denominator),
        )
    for i in [1, 2]:
        for a in [None] + sorted(set(x for x in rest if x[0] == i)) + [(i, 0)]:
            for z in [None] + [x for x in rest if x[0] == i + 2]:
                c = (-1) ** (1 + int(a is not None) + int(z is not None)) * q[
                    i - 1
                ] ** 5
                W = list(rest)
                if a:
                    if a[1] == 0:
                        c *= poles(m)[i - 1]
                    else:
                        c *= W.count(a)
                        W.remove(a)
                if z:
                    W.remove(z)
                ds = [a[1] if a else None, None, None, None, z[1] if z else None]
                for j in [None] + (
                    [h for h, k in enumerate(ds) if k is None] if B[2] else []
                ):
                    r = ds.count(None) - int(j is not None)
                    if r > B[0]:
                        continue
                    fm = fan4(
                        tuple(
                            (2 if h == j else 0) if k is None else k
                            for h, k in enumerate(ds)
                        )
                    )
                    tail = (
                        ((0, 0),) * (B[0] - r)
                        + ((0, 2),) * (B[2] - int(j is not None))
                        + tuple(W)
                    )
                    for (l, f), v in fm.items():
                        word(
                            out,
                            ((5 if a else i + 2, l), (5 if z else i, f)) + tail,
                            c * v * perm(B[0], r),
                        )
    return out


def elimination(T, v, coord=None):
    while v:
        k = max(v)
        if k not in T:
            T[k] = (v, coord)
            return
        u, w = T[k]
        coef = -v[k] / u[k]
        plus(v, u, coef)
        if coord is not None:
            plus(coord, w, coef)
    return coord


@cache
def fast2(m, q):
    # As in the earlier ordinary-jet operator, group equal B slots
    # before enumerating ordered choices. At most one partner occurs.
    assert sum(i >= 3 for i, d in m) == 1

    B = Counter(j for i, j in m if i == 0)
    rest = tuple(w for w in m if w[0])
    out = {}

    def slot(B):
        return tuple((0, k) for k in sorted(B) for _ in range(B[k]))

    def ways(B, n):
        if n == 0:
            yield 1, (), slot(B)
        else:
            for d, k in B.items():
                if k:
                    B[d] -= 1
                    for v, ds, rem in ways(B, n - 1):
                        yield v * k, (d,) + ds, rem
                    B[d] += 1

    for v, ds, rem in ways(B, 2):
        w = dg["tad"](*ds)
        word(
            out,
            ((5, 2 + sum(ds)),) + rem + rest,
            sum(t**3 for t in q) * v * fmpq(w.numerator, w.denominator),
        )
    for i in [1, 2]:
        for a in [None] + sorted(set(x for x in rest if x[0] == i)) + [(i, 0)]:
            for z in [None] + [x for x in rest if x[0] == i + 2]:
                c = (-1) ** (1 + int(a is not None) + int(z is not None)) * q[
                    i - 1
                ] ** 3
                W = list(rest)
                if a:
                    if a[1] == 0:
                        c *= poles(m)[i - 1]
                    else:
                        c *= W.count(a)
                        W.remove(a)
                if z:
                    W.remove(z)
                for v, ds, rem in ways(B, 1 + int(a is None) + int(z is None)):
                    ds = ((a[1],) if a else ()) + ds + ((z[1],) if z else ())
                    for l, r, t in dg["fan"](*ds):
                        word(
                            out,
                            ((5 if a else i + 2, l), (5 if z else i, r))
                            + rem
                            + tuple(W),
                            v * c * fmpq(t.numerator, t.denominator),
                        )
    return out


def degree_zero(h, n):
    for p in range(0, n):
        for pos in slots(h, p):
            for i in range(1, n - p):
                for j in range(1, n - p - i + 1):
                    for w in scalars(i, j, n - p):
                        yield ((0, 0),) * (h - len(pos)) + pos + w


def echelon(cols):
    # Sparse exact column operations. Use a short column and a rare row
    # therein, retaining each pivot column for later image tests.

    rows = {}
    for i, v in enumerate(cols):
        for j in v:
            rows.setdefault(j, set()).add(i)
    queue = []
    for i, v in enumerate(cols):
        if v:
            heappush(queue, (len(v), i))
    while queue:
        n, i = heappop(queue)
        v = cols[i]
        if len(v) != n:
            continue
        p = min(v, key=lambda j: len(rows[j]))
        for j in v:
            rows[j].remove(i)
        for k in list(rows[p]):
            u = cols[k]
            c = -u[p] / v[p]
            for j, r in v.items():
                if j not in u:
                    rows[j].add(k)
                u[j] = u.get(j, 0) + c * r
                if not u[j]:
                    del u[j]
                    rows[j].remove(k)
            if u:
                heappush(queue, (len(u), k))
        cols[i] = {}
        yield p, v


def echelon2(cols):
    T = list(echelon(cols))

    def reduce(v):
        for p, u in T:
            if p in v:
                plus(v, u, -v[p] / u[p])
        return v

    return T, reduce


def tv(v, q):
    out = {}
    for m, c in v.items():
        plus(out, op(m, q, False), c)
    return out


def ghost7(q):
    T, red = echelon2([op(m, q, False) for m in basis(4, 9, False)])
    U = {}
    for j, ws in [(5, [(1, 1, 1)]), (4, [(2, 1, q[1]), (1, 2, -1)])]:
        v = {}
        for r, s, c in ws:
            plus(v, fast2(((0, 0),) * 6 + ((1, r), (2, s), (5, j)), q), c)
        elimination(U, red(v))
    return len(T), len(U)


def rawrank(q):
    # First take the quotient by D on all target primitives. Then add
    # Q_2 from a basis of classical classes at the intermediate count.
    # Finally solve D Y = -Q_2 X and reduce Q_4 X + Q_2 Y.

    a = 8

    TT, reduce = echelon2([op(m, q, False) for m in polar(a - 4, 10)])
    assert len(TT) == 3980 - 2 * int(q[1] == -2)
    S = {}
    K = []
    for m in basis(a, 6, True):
        vv = elimination(S, op(m, q, False), {m: fmpq(1)})
        if vv:
            K.append(vv)
    W = {}
    U = {}
    V = {}
    _, red = echelon2([op(m, q, False) for m in degree_zero(a - 2, 8)])
    assert len(K) == 12
    all_y = sorted(
        [(m, op(m, q, False)) for m in polar(a - 2, 8)], key=lambda t: len(t[1])
    )

    def image(v):
        s = {}
        for j, c in v.items():
            plus(s, fast2(j, q), c)
        return s

    ranks = Counter(t for m, col in all_y for t in col)
    weights = {m: i for i, m in enumerate(sorted(ranks, key=lambda m: (-ranks[m], m)))}

    def convert(v):
        return {weights[m]: c for m, c in v.items()}

    for m, col in all_y:
        co = elimination(W, convert(col), {m: fmpq(1)})
        if co:
            red(co)
            if co and elimination(V, co.copy()) is None:
                elimination(U, reduce(image(co)))
    base = len(U)
    assert (len(W), len(V), base) == (793, 24, 16 + int(q[1] == -2))
    for xx in K:
        z = convert(image(xx))
        y = {}
        assert elimination(W, z, y) is not None
        red(y)
        v = image(y)
        for j, c in xx.items():
            plus(v, q4(j, q), c)
        assert not tv(v, q)
        elimination(U, reduce(v))

    assert len(U) - base == 4
    rank7, ghost = ghost7(q)
    assert (rank7, ghost) == (346 - int(q[1] == -2), 2)
    return dict(
        charges=q,
        ghost_seven=[rank7, ghost],
        target_boundaries=len(TT),
        source_cycles=len(K),
        intermediate_rank=len(W),
        intermediate_classes=len(V),
        incoming_d2=base,
        with_d4=len(U),
        image=len(U) - base,
    )


if __name__ == "__main__":
    print(json.dumps([rawrank((1, v)) for v in (2, -2)], indent=2))

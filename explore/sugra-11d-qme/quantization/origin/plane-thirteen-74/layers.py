"""Positive Witt ranks at Cartan degree 13, weight 74."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
eleven = here.parent / "plane-eleven"
lib = run_path(str(eleven / "common.py"))
Profile = lib["Profile"]
profiles = lib["profiles"]


@cache
def comp(x, r):
    if not r:
        return ((),) if not x else ()
    if r == 1:
        return ((x,),)
    return tuple((i,) + t for i in range(x + 1) for t in comp(x - i, r - 1))


@cache
def groups(m):
    ret = Counter()
    for f in product(*(range(i + 1) for i in range(m))):
        b = sum(i == j for i, j in enumerate(f))
        if b < 2 or b > min(m - 1, 12 - m):
            continue
        pos = []
        n = [0] * b
        sgn = [0] * b
        edges = [[0] * b for _ in range(b)]
        roots = 0
        for i, j in enumerate(f):
            if i == j:
                pos.append(roots)
                roots += 1
            else:
                pos.append(pos[j])
            x = pos[-1]
            n[x] += 1
            for k in range(j if i != j else 0, i):
                y = pos[k]
                if x == y:
                    sgn[x] += 1
                else:
                    edges[x][y] += 1
                    edges[y][x] += 1
        a = [3 * n[i] - 1 - sgn[i] for i in range(b)]
        sort = sorted(
            range(b), key=lambda i: (-n[i], a[i], sum(edges[i]), sorted(edges[i]))
        )
        ret[
            tuple(n[i] for i in sort),
            tuple(a[i] for i in sort),
            tuple(edges[i][j] for i, j in combinations(sort, 2)),
        ] += 1
    groups0 = {}
    for (n, a, c), h in ret.items():
        groups0.setdefault(len(n), []).append((n, a, c, h))
    return groups0


def profiles0(T, m, j, b, s):
    """At b=1 use one test per possible internal degree, ignoring multiplicities."""
    ret = Counter()
    q = j - 1 - m - b - s
    if b == 1:
        for d in range(comb(m - 1, 2) + 1):
            D = T + 2 * m - comb(m, 2) - m * s + d
            if D < comb(s, 2) + q * (3 * q - 1) // 2:
                continue
            if q == 0 and D != comb(s, 2):
                continue
            a = (T + s + 2 * m - comb(m, 2) + d,) + (0,) * s
            c = (m,) * s + (0,) * comb(s, 2)
            ret[Profile(m, b, s, j, 0, a, c)] = 1
        return ret
    for n, a, c, h in groups(m)[b]:
        dd = T + s - m + b
        D = sum(a) + dd - sum(c) - b + 1 - s - m * s
        if D < comb(s, 2) + q * (3 * q - 1) // 2:
            continue
        k = sum(u > 1 for u in n)
        edge = dict(zip(combinations(range(b), 2), c))

        def coef(i, j, n=n, edge=edge):
            if i >= b:
                return 0
            if j >= b:
                return n[i]
            return edge[min(i, j), max(i, j)]

        for v in comp(dd, k):
            raw = tuple(a[i] + (v[i] if i < k else 0) for i in range(b))
            ordered = sorted(range(b), key=lambda i: (-raw[i], -n[i]))
            order = ordered + list(range(b, b + s))
            av = tuple(raw[i] for i in ordered) + (0,) * s
            cv = tuple(coef(i, t) for i, t in combinations(order, 2))
            p = Profile(m, b, s, j, 0, av, cv)
            assert p.D == D and p.q == q
            ret[p] += h * prod(comb(w + n[i] - 2, n[i] - 2) for i, w in enumerate(v))
    return ret


def clip(p, K):
    assert p.D >= K and p.s < len(p.a) - 1
    return p._replace(c=(p.c[0] + p.D - K,) + p.c[1:])


def strip(p, d):
    edges = dict(zip(combinations(range(len(p.a)), 2), p.c))
    keep = (0, *range(2, len(p.a)))
    c = tuple(
        edges[i, j] + (edges[1, j] if i == 0 else 0) for i, j in combinations(keep, 2)
    )
    return p._replace(
        j=p.j - 1,
        b=p.b - 1,
        a=(d + sum(c) + len(keep) - 1 - sum(p.a[2:]), *p.a[2:]),
        c=c,
    )


def symmetric(N, s=2):
    n = tuple(sorted(N, reverse=True))
    m = sum(n)
    b = len(n)
    active = sum(j > 1 for j in n)
    for u in comp(37 + s, active):
        v = u + (0,) * (b - active)
        for d in product(*(range(comb(i - 1, 2) + 1) for i in n)):
            a = tuple(2 * i - comb(i, 2) + w + k for i, w, k in zip(n, v, d)) + (0,) * s
            c = tuple(
                n[i] * n[j] if j < b else n[i] if i < b else 0
                for i, j in combinations(range(b + s), 2)
            )
            p = Profile(m, b, s, 13, 0, a, c)
            assert p.D == 38 - b + 2 * m - comb(m, 2) - m * s + sum(d)
            yield p


def clipped(P, K, rank):
    # Keep the final s tails alternating. Never discard an edge shift.
    assert P and all(p.b > 1 and p.D >= K for p in P)
    C = {clip(p, K) for p in P}
    assert all(n == i + o for n, i, o in rank(C).values())
    q, n = next(iter(P)).q, len(next(iter(P)).a) - 1
    assert all(p.q == q and len(p.a) == n + 1 for p in P)
    print("  clip", q, n, K, len(P), len(C), flush=True)
    if (q, n) in ((0, 3), (1, 2)):
        # Two-variable recurrence or the degree-one one-variable formula.
        assert K >= 7 and all(all(a >= 2 for a in p.a[2 : p.b]) for p in P)
        return
    B = {strip(p, d) for p in P for d in range(K + 1, p.D + 1)}
    assert all(p.q == q and p.D > K for p in B)
    fixed = {p for p in B if p.b == 1 or n == 2}
    assert all(n0 == i + o for n0, i, o in rank(fixed).values())
    if B - fixed:
        clipped(
            B - fixed,
            {(0, 3): 7, (0, 4): 9, (1, 2): 12, (1, 3): 14, (2, 2): 23}[q, n - 1],
            rank,
        )


def low(rank):
    P = {
        p: h
        for m in range(2, 5)
        for p, h in profiles(37, m, 13)
        if p.D >= comb(p.s, 2) + p.q * (3 * p.q - 1) // 2
    }
    totals = Counter()
    print("low", len(P))
    print("m b s q D second-coefficient multiplicity dim in out bound")
    for p, (n, i, o) in sorted(rank(P).items()):
        if n > i + o:
            assert p.m == 4 and p.b > 1
            bound = P[p] * (n - i - o)
            print(p.m, p.b, p.s, p.q, p.D, p.a[1], P[p], n, i, o, bound)
            totals[p.s] += bound
    print("m4 by tails", sorted(totals.items()), "total", sum(totals.values()))
    assert sum(totals.values()) == 166


def single(rank):
    P = {
        p
        for m in range(7, 12)
        for s in range(12 - m)
        for p in profiles0(37, m, 13, 1, s)
    }
    print("one-position tests", len(P))
    rem = set()
    for p, (n, i, o) in sorted(rank(P).items()):
        if n == i + o:
            continue
        d = p.D - 37 - 2 * p.m + comb(p.m, 2) + p.m * p.s
        print("one", p.m, p.s, p.q, d, p.D, n, i, o)
        assert n - i - o == 1
        rem.add((p.m, p.s, d))
    assert rem == {
        (7, 2, 0),
        (7, 3, 0),
        (7, 3, 1),
        (7, 3, 2),
        (7, 4, 4),
        (8, 3, 2),
        (9, 2, 0),
    }


def ordered(rank):
    limits = {
        (7, 2, 0): None,
        (7, 2, 1): 19,
        (7, 3, 0): 23,
        (7, 3, 1): 14,
        (7, 4, 0): 14,
        (7, 4, 1): 9,
        (7, 5, 0): 9,
        (8, 2, 0): None,
        (8, 2, 1): 11,
        (8, 2, 2): 7,
        (8, 3, 0): 12,
        (8, 3, 1): 7,
        (8, 4, 0): 7,
        (6, 4, 0): 26,
        (6, 4, 1): 17,
        (6, 4, 2): 11,
        (6, 5, 0): 17,
        (6, 5, 1): 11,
    }
    for (m, b, s), K in limits.items():
        P = profiles0(37, m, 13, b, s)
        assert all(a >= 2 for p in P for a in p.a[:b])
        print(
            "ordered",
            m,
            b,
            s,
            len(P),
            min(p.D for p in P),
            max(p.D for p in P),
            flush=True,
        )
        if K is None:
            assert all(n == i + o for n, i, o in rank(P).values())
        else:
            clipped(P, K, rank)
    for n in ((5, 1, 1), (4, 2, 1), (3, 3, 1), (3, 2, 2)):
        P = set(symmetric(n))
        C = {clip(p, 9) for p in P}
        assert all(n0 == i + o for n0, i, o in rank(C).values())
        print("three positions", n, len(P), len(C), flush=True)


def uniform():
    v = run_path(str(eleven / "variable.py"))
    A = v["A"]
    for q, s, K in [(0, 2, 7), (1, 2, 13), (0, 3, 8)]:
        for f in range(1, 4):
            t = v["Transfer"]((A,) + (1,) * s, (0,) + (7,) * s, (f,) * s)
            n = len(t.basis(q, K))
            h = 0
            for j in range(max(1, q), q + 2):
                r, M = v["reduced"](t, j, K)
                # No lower cutoff on the parameter g.
                k, L, R = v["check"](M, float("-inf"), -1, N=10)
                maximum = max(g - 2 * a for a, g in L + R)
                assert maximum < (17 if s == 2 else 16)
                h += r + k
                print("two positions", q, s, f, K, n, j, r, k, maximum)
            assert h == n
    F = run_path(str(eleven / "fixed.py"))
    T = F["Fast"]((1, 1), (7, 7), (0,))
    r = F["analyze"](T, 1, 8, 14)
    t = F["analyze"](T, 2, 8, 14)
    assert r[0] + t[0] == len(T.basis(1, 8)) and r[-1] == t[-1] == 14
    print("two ordered tails", len(T.basis(1, 8)), r, t)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    cap = run_path(str(here.parent / "plane-ten" / "cap.py"))
    prefix = cap["matrix_rows"]()
    with lib["build"](eleven / "ranks.cpp") as exe:

        def rank(P):
            assert all(p.q <= 5 and p.D < 51 for p in P)
            return lib["ranks"](exe, prefix, sorted(P))

        low(rank)
        single(rank)
        ordered(rank)
    uniform()


if __name__ == "__main__":
    main()

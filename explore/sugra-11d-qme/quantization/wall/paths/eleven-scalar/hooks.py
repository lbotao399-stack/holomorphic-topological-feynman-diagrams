"""Primitive support for determinant order eleven. See hooks.md."""

import sys
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, pairwise, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import (
    Hmap,
    P,
    add,
    allmult,
    axpy,
    extend,
    group,
    inc,
    invariants,
    kostant,
    merge,
    outgoing,
    paths,
    ranks,
    sh,
    show,
    strips,
    unpack,
)


@cache
def vert(a, p):
    return tuple(
        z
        for I in combinations(range(5), p)
        for z in [tuple(x + (i in I) for i, x in enumerate(a))]
        if all(x >= y for x, y in pairwise(z))
    )


@cache
def shifted(alpha, L, n):
    if alpha[0] > n:
        return set()
    if not L:
        return {alpha}
    return set().union(*(shifted(v, L[1:], n) for v in vert(alpha, L[0])))


@cache
def candidates(m, d, n):
    out = set()
    for I in sh(m):
        assert I[0] <= 1
        for ap in combinations_with_replacement(range(n + 1), 4):
            a = ap[::-1]
            if sum(a[i // 2] for i in I) - sum(a) != d:
                continue
            alpha = tuple(a[i // 2] + 3 + r - i for r, i in enumerate(I))
            if alpha[0] > n:
                continue
            out.add(alpha)
    return out


def support(q, n):
    """A preliminary superset, using labelled exterior factors before all projections."""
    S = set()
    for _, _, _, m, d, L in paths(q):
        for alpha in candidates(m, d, n):
            S.update(shifted(alpha, L, n))
    return S


@cache
def horizontalstrip(w):
    # given W possible smaller P with W/P horizontal
    return set(product(*(range(b, a + 1) for a, b in zip(w, w[1:] + (0,)))))


@cache
def shrink(w, m):
    out = set()
    for ix in combinations(range(5), m):
        u = tuple(k - (i in ix) for i, k in enumerate(w))
        if min(u) >= 0 and all(x >= y for x, y in pairwise(u)):
            out.add(u)
    return out


def couplers(h, cycles, t=2):
    # det11 target with vector polarizations moved to RHS
    S = {(11,) * 5}
    for _ in range(h):
        S = {v for w in S for v in vert(w, 1)}
    for _ in range(max(0, h - 1) + len(cycles)):
        S = {v for w in S for v in horizontalstrip(w)}
    if h:
        S = {v for w in S for v in horizontalstrip(w) if sum(w) - sum(v) <= t}
    for i in cycles:
        S = {v for w in S for v in shrink(w, i)}
    return S


def alltests():
    tests = defaultdict(set)
    for h in range(5):
        for four in range((6 - h) // 4 + 1):
            for two in range((6 - h - 4 * four) // 2 + 1):
                r = (2,) * two + (4,) * four
                q = 27 - h - 2 * two - 4 * four
                if q > 25 or (q == 25 and h == 0):
                    continue
                S = support(q, 11 + h)
                K = S & couplers(h, r)
                print(
                    "vectors",
                    h,
                    "cycles",
                    r,
                    "gauge",
                    q,
                    "candidate types",
                    len(K),
                    flush=True,
                )
                tests[q].update(K)
                candidates.cache_clear()
                shifted.cache_clear()
                horizontalstrip.cache_clear()
                vert.cache_clear()
    # The single closed two-form gives a hook (k,1).
    single = {(11, 11, 11, 10, v) for v in range(11)}
    print("one current, gauge 25", len(single), "types")
    tests[25].update(single)
    # The vector after integration off its skew potential needs point shape (12,12,11,11,11).
    tests[26].update((12, a, 11, 11, b) for a in (11, 12) for b in range(12))
    print("one vector, gauge 26", len(tests[26]), "types")
    return tests


def doubled(v, x, q, N, tau):
    """The only square move needed, from 01237 to 01247."""
    assert x[7] == (0, 1, 2, 3, 7) and x[6][1] - x[6][2] == 1
    assert not list(outgoing(x, N, v))
    target = (0, 1, 2, 4, 7)
    mu = tuple(N - 3 - i for i in reversed(x[5]))
    for _ in range(2):
        t = {}
        for j, col in extend(v, 1, mu).items():
            for (w, y), value in col.items():
                for i in range(3):
                    D = Hmap(y, 0, i)
                    for q1, c in merge(w, j, i):
                        for y1, z in D.items():
                            add(t, (q1, y1), value * c * z)
        mu = inc(mu, 1, 1)
        v = t
    assert v
    targets = [
        x0 for x0 in allmult(q + 1, N, tau) if group(x0) == group(x) and x0[7] == target
    ]
    F = {}
    for x0 in targets:
        for p1, t in invariants(x0, N, tau):
            if p1 in v:
                axpy(F, t, v[p1])
    assert F == v
    out = {}
    for x0 in targets:

        def belongs(w, case=x0):
            labels = [unpack(m // 32) for m in w]
            theta = sum(k == 1 for k, p, r in labels)
            words = tuple(
                sorted((k, (p < 2) - (r >= 2)) for k, p, r in labels if k > 1)
            )
            return theta == case[1] and words == case[2]

        section = {p1: c for p1, c in v.items() if belongs(p1[0])}
        for J1, T in outgoing(x0, N, section):
            for p1, c in T.items():
                add(out, (J1, p1), c)
    assert not out
    return len(v)


def study(q, w):
    N = w[0]
    tau = tuple(N - x for x in reversed(w))
    terms = list(allmult(q, N, tau))
    A = list(allmult(q - 1, N, tau))
    tr, Z = ranks(N, terms, A, tau, False)
    assert tr[1] == tr[0] + tr[2] + len(Z)
    for x, _, v in Z:
        print("double", q, w, show(x), "nonzero entries", doubled(v, x, q, N, tau))
    strips.cache_clear()
    kostant.cache_clear()
    return (*tr, len(Z))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("prime", P)
    T = alltests()
    print("gauge, type count, incoming, middle, outgoing, second differential")
    expected = {
        21: (21, 0, 16, 16, 0),
        22: (1, 0, 1, 1, 0),
        23: (19, 0, 10, 10, 0),
        24: (139, 0, 115, 115, 0),
        25: (100, 6, 458, 448, 4),
        26: (24, 31, 1524, 1478, 15),
    }
    assert T.keys() == expected.keys()
    for q in sorted(T):
        R = [study(q, w) for w in sorted(T[q])]
        result = (len(R), *map(sum, zip(*R)))
        print("ranks", q, *result, flush=True)
        assert result == expected[q]

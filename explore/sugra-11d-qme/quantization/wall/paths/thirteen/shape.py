"""Support by the exterior powers of the full rectangular representation."""

import sys
from collections import Counter
from functools import cache, lru_cache
from itertools import combinations, pairwise, product
from pathlib import Path

sys.path[:0] = [
    str(Path(__file__).resolve().parents[1] / name)
    for name in ("twelve", "eleven-scalar")
]
import check as c


@cache
def seg(k, ch, u):
    odd = (k + (ch == 0)) % 2
    colours = (
        (-1, 0, 0, 1) if ch == 0 else ((0,) if k % 2 == (ch == -1) else (-1, 0, 1))
    )
    basis = [
        (tuple(int(i in ix) for i in range(5)), s)
        for ix in combinations(range(5), k)
        for s in colours
    ]
    v = [Counter() for i in range(u + 1)]
    v[0][(0, 0, 0, 0, 0), 0] = 1
    for j, (y, s) in enumerate(basis):
        for i in range(min(j + 1, u), 0, -1) if odd else range(1, u + 1):
            z = v[i]
            for (w, a), n in v[i - 1].items():
                z[
                    (w[0] + y[0], w[1] + y[1], w[2] + y[2], w[3] + y[3], w[4] + y[4]),
                    a + s,
                ] += n
    return v[u]


c.segment = seg


@cache
def pieces(n, t):
    if t == 2:
        return tuple(
            (a, b, n - a - b) for a in range(min(n, 10) + 1) for b in range(n - a + 1)
        )
    if t == 3:
        return tuple(
            (a, b, n - a - b) for b in range(min(n, 5) + 1) for a in range(n - b + 1)
        )
    if t == 4:
        return tuple((a, 0, n - a) for a in range(min(n, 5) + 1))
    if t == 5:
        return tuple(
            (a, b, n - a - b) for a in range(n + 1) for b in range(min(n - a, 10) + 1)
        )
    if t == 6:
        return ((0, 0, n),) if n <= 1 else ()
    raise AssertionError(t)


@cache
def parts(t):
    out = []
    for (a, b, u), (d, e, f), (g, _, h), (i, j, t5), (_, __, m) in product(
        *(pieces(t.count(x), x) for x in (2, 3, 4, 5, 6))
    ):
        slots = (
            (2, a, 1),
            (4, b, 0),
            (3, d, 0),
            (1, e, 1),
            (4, g, 1),
            (5, i, 0),
            (3, j, 1),
        )
        V = tuple(sorted((k, p, s) for k, p, s in slots if p))
        W = tuple(
            sorted(
                (k, p, s)
                for k, p, s in ((4, u, 1), (4, f, 0), (6, h, 1), (6, t5, 0), (8, m, 1))
                if p
            )
        )
        out.append((V, W, b - e - j))
    return out


@cache
def weights(n, k, a, s):
    if a == 0:
        return {(0,) * n: 1}
    if k == n:
        return {(a,) * n: 1} if not s or a < 2 else {}
    if k * 2 > n:
        return {tuple(a - i for i in z): v for z, v in weights(n, n - k, a, s).items()}
    basis = [tuple(int(j in S) for j in range(n)) for S in combinations(range(n), k)]
    W = [Counter() for _ in range(a + 1)]
    W[0][(0,) * n] = 1
    for x in basis:
        for j in range(a, 0, -1) if s else range(1, a + 1):
            for y, m in W[j - 1].items():
                W[j][tuple(u + v for u, v in zip(x, y))] += m
    return W[-1]


@cache
def full(v, M):
    if not M:
        return {v}
    n = len(v)
    if M[0][1] == 1:
        return set().union(*(full(y, M[1:]) for y in vert(v, M[0][0])))
    W = weights(n, *M[0])
    out = Counter()
    for w, a in W.items():
        t = tuple(y + x - i for i, (x, y) in enumerate(zip(v, w)))
        if len(set(t)) < n:
            continue
        z = tuple(y + i for i, y in enumerate(sorted(t, reverse=True)))
        out[z] += a * (-1) ** sum(x < y for i, x in enumerate(t) for y in t[i + 1 :])
    assert not any(x < 0 for x in out.values())
    return set().union(*(full(y, M[1:]) for y in +out))


@cache
def vert(a, p):
    return tuple(
        z
        for I in combinations(range(len(a)), p)
        for z in [tuple(x + (i in I) for i, x in enumerate(a))]
        if all(x >= y for x, y in pairwise(z))
    )


@cache
def possible(L, T, W):
    if (
        max((u for k, u, s in W if k == 4), default=0) <= 2
        and sum(u for k, u, s in W) <= 3
    ):
        return T in full(L, W)
    change = tuple(sorted((t - u for u, t in zip(L, T)), reverse=True))
    return all(
        sum(change[:i]) <= sum(min(k, i) * u for k, u, s in W) for i in range(1, 8)
    )


def generate(ell, t, m, N, tau):
    for v, w, z in parts(t):
        if not (0 <= m + z <= 15):
            continue
        d = 5 * (N - 3) + 15 - ell - sum(t) - sum(tau)
        for s in full(tau, v):
            alpha = tuple(N - 3 - x for x in reversed(s))
            for I in c.sh(m + z):
                beta = tuple(x + y - i for i, (x, y) in enumerate(zip(alpha, I)))
                if any(x < y for x, y in pairwise(beta)):
                    continue
                g = 2 * d + sum(k * u for k, u, p in w) - sum(beta)
                if g < 0:
                    continue
                missing = tuple(j for j in range(8) if j not in I)
                lo = tuple(
                    next((beta[i] for i, r in enumerate(I) if r > j), 0)
                    for j in missing
                )
                hi = tuple(
                    next((beta[i] for i, r in reversed(list(enumerate(I))) if r < j), g)
                    for j in missing
                )
                if not sum(lo) <= g <= sum(hi):
                    continue
                yield v, w, z, s, alpha, I, beta, g, missing, lo, hi


@lru_cache(maxsize=2048)
def bgen(*args):
    return tuple(generate(*args))


def surviving(L, ell, t, m, N, tau):
    for v, w, z, s, alpha, I, beta, g, missing, lo, hi in bgen(ell, t, m, N, tau):
        u = sum(y for x, y, i in w)
        if any(not L[i] <= b <= L[i] + u for i, b in zip(I, beta)):
            continue
        low = tuple(max(v, L[j]) for v, j in zip(lo, missing))
        high = tuple(min(v, L[j] + u) for v, j in zip(hi, missing))
        if not sum(low) <= g <= sum(high) or any(l > h for l, h in zip(low, high)):
            continue
        for aa in range(low[0], high[0] + 1):
            for bb in range(low[1], min(high[1], aa) + 1):
                cc = g - aa - bb
                if not low[2] <= cc <= min(high[2], bb):
                    continue
                gamma = tuple(
                    x + 5 + i - j for i, (x, j) in enumerate(zip((aa, bb, cc), missing))
                )
                if not c.spin(gamma)[0]:
                    continue
                F = list(L)
                for p, y in zip(I, beta):
                    F[p] = y
                for p, y in zip(missing, (aa, bb, cc)):
                    F[p] = y
                if possible(L, tuple(F), w):
                    yield v, w, z, s, tuple(F), I, gamma


def possible_sectors(G, m, N=13, tau=(0,) * 5):
    ell, a, t = G
    L = tuple(x for x in a for _ in range(2))
    assert sum(a) == 5 * N - ell - sum(t) - sum(tau)
    return surviving(L, ell, t, m, N, tau)


def reset():
    for f in (
        seg,
        weights,
        vert,
        full,
        possible,
        bgen,
        c.strips,
        c.kostant,
        c.multiplicity,
    ):
        f.cache_clear()

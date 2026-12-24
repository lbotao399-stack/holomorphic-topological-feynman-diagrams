"""Rectangular differential, including the longer root strings."""

from collections import defaultdict
from itertools import combinations_with_replacement

import check as c

from projected import linear_rank


def lifted(x, N, v):
    alpha, a, I = x[5:8]
    for r, h in enumerate(I):
        if h >= 7 or h + 1 in I:
            continue
        mu = tuple(N - 3 - z for z in reversed(alpha))
        d = 1 + a[h // 2] - a[(h + 1) // 2]
        row = h - r
        J = I[:r] + (h + 1,) + I[r + 1 :]
        sign = (-1) ** sum(j - i for i, j in enumerate(I[: r + 1]))
        u = v
        for s in range(d):
            t = {}
            for j, col in c.extend(u, 4 - r, mu).items():
                for (w, y), value in col.items():
                    for i in range(3):
                        D = c.Hmap(y, row, i)
                        if not D:
                            continue
                        for z1, cc in c.merge(w, j, i):
                            for y1, z in D.items():
                                c.add(t, (z1, y1), value * cc * z)
            u = t
            mu = c.inc(mu, 4 - r, 1)
        yield J, {k: sign * f % c.P for k, f in u.items()}


def long_rank(terms, N, tau):
    cols = []
    for x in terms:
        for _, v in c.invariants(x, N, tau):
            z = {}
            for J, t in lifted(x, N, v):
                for k, f in t.items():
                    c.add(z, (J, c.code(*k)), f)
            cols.append(z)
    return len(cols) - sum(1 for _ in c.nullspace(cols))


def confirm_analytic(group, terms):
    ell, pairs, _cost = group
    assert ell == 17 and pairs[1:] == (6, 6, 6)
    for x in terms:
        assert x[7] == (0, 1, 2, 3, 4) and x[8] == (6, 6, 6)
        assert x[1] >= 2 and x[2].count((2, 0)) <= 5
        mu = tuple(9 - z for z in reversed(x[5]))
        assert mu[0] == mu[1] == mu[2]


def run(q, w):
    N = w[0]
    tau = tuple(N - i for i in reversed(w))
    by = defaultdict(lambda: [[], []])
    for j in (0, 1):
        for x in c.allmult(q - j, N, tau):
            by[c.group(x)][j].append(x)
    total = [0] * 7
    for G, (T, L) in sorted(by.items()):
        if not T:
            continue
        middle = sum(x[-1] for x in T)
        analytic = 0
        if q == 29 and middle in (131, 203) and G[1] in ((6, 6, 6, 6), (7, 6, 6, 6)):
            assert not L
            confirm_analytic(G, T)
            analytic = middle
            i = r = 0
        else:
            i = linear_rank(L, N, tau)
            r = linear_rank(T, N, tau, check=q <= 26)
        more_i = more_r = 0
        if i + r + analytic < middle:
            more_i = long_rank(L, N, tau) - i
            more_r = long_rank(T, N, tau) - r
            print("strings", q, w, G, i, middle, r, more_i, more_r)
        lost = middle - i - r - more_i - more_r - analytic
        assert min(more_i, more_r, lost) >= 0
        if lost:
            assert q == 29 and G == (17, (10, 9, 9, 9), (3, 3)) and lost == 1
            assert len(T) == 1 and T[0][7] == (1, 2, 3, 4, 6)
        total = [
            x + y for x, y in zip(total, (i, middle, r, more_i, more_r, analytic, lost))
        ]
        c.highest.cache_clear()
        c.place.cache_clear()
    c.strips.cache_clear()
    c.kostant.cache_clear()
    print("ranks", q, w, *total)
    return total


def spectator(a, m, tau):
    out = []
    for I in c.sh(m):
        alpha = tuple(a[i // 2] + r - i for r, i in enumerate(I))
        J = [j for j in range(8) if j not in I]
        g = tuple(a[i // 2] + r + 5 - i for r, i in enumerate(J))
        mu = tuple(9 - t for t in reversed(alpha))
        if min(mu) < 0:
            continue
        for w in combinations_with_replacement(((2, -1), (3, 0), (4, 1)), 2):
            if sum(k for k, i in w) + sum(tau) != sum(mu):
                continue
            H = c.multiplicity(0, w, mu, tau)
            sc = c.spin(g)
            u = sum(H[i] * sc[i] for i in H)
            if u:
                out.append((17, 0, w, m, 0, alpha, a, I, g, H, sc, u))
    return out


def creation():
    for a in ((10, 9, 8, 8), (9, 9, 9, 8)):
        for m, t in ((6, 4), (5, 2)):
            tau = (1,) * t + (0,) * (5 - t)
            T = spectator(a, m, tau)
            n = sum(x[-1] for x in T)
            r = linear_rank(T, 12, tau, check=True)
            assert r == n
            print("creation", a, m, t, n, r)


def test(tests):
    for q in sorted(tests):
        values = [run(q, w) for w in sorted(tests[q])]
        print("total", q, *map(sum, zip(*values)))
    creation()

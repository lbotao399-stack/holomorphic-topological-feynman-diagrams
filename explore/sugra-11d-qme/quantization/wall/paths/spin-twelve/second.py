"""Pfaffian and spatial bounds for the second family and its upper edge."""

from collections import Counter
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, pairwise

import first


@cache
def shuffles(H):
    assert 0 <= H <= 9
    return tuple(I for I in combinations(range(8), 5) if sum(I) == 10 + H)


# Length, head count and last ends of a passive positive-cost path.
# Retain even the zero colour types, except for the already separated ZZ singleton.
marks = tuple(
    (p, a, t)
    for p in range(1, 6)
    for a in range(3)
    for t in range(3 - a)
    if p > a and (p - a, t) != (1, 0) and (p, a, t) != (1, 0, 2)
)


@cache
def words(b, index=0):
    if b == 0:
        return ((),)
    return tuple(
        ((p, a, t),) + tail
        for i, (p, a, t) in enumerate(marks[index:], index)
        if p - a <= b
        for tail in words(b - p + a, i)
    )


@cache
def compact(q, m, upper):
    # Combine profiles giving identical necessary spatial inequalities.
    seen = set()
    for ell in range(17, 22):
        for j in range(10):
            budget = q - 19 - j - 2 * (ell - 17)
            for k in range(3):
                for zz in range(min(5, budget) + 1 if upper else 1):
                    for charge in range(budget - zz + 1):
                        for ws in words(charge):
                            y = 2 * m + 2 + j - k - 2 * zz - sum(t for p, a, t in ws)
                            if not 0 <= y <= 10:
                                continue
                            b = y + k
                            count = budget - zz - charge
                            for O in range(count + 1):
                                H = count - O
                                d0 = (
                                    -ell
                                    + m
                                    - b
                                    - 2 * O
                                    - sum(p - a + 1 for p, a, t in ws)
                                    - 2 * zz
                                )
                                S0 = 2 * O + y + sum(p for p, a, t in ws) + zz
                                low = (
                                    max(0, y - 8)
                                    + int(zz == 5)
                                    + sum(p == 5 for p, a, t in ws)
                                )
                                seen.add((d0, O, H, S0, low))
    return tuple(sorted(seen))


@cache
def survive(a, d, h, k, N, L=8):
    # F in S_lambda W * wedge^k(Lambda^4 W), λ paired of size 2d
    # tail F <= L*k.
    assert h <= 9
    if d < 0 or 2 * d + 4 * k > 2 * (N - 2) + (L + 1) * k:
        return ()
    out = set()
    for row in shuffles(h):
        assert row[0] <= 1
        fixed = {i: a[r] + i - r for r, i in enumerate(row)}
        b = list(fixed.values())
        if any(b[i] < b[i + 1] for i in range(4)) or min(b) < 0:
            continue
        missing = tuple(i for i in range(8) if i not in row)
        low = tuple(
            max((v for j, v in fixed.items() if j >= i), default=0) for i in missing
        )
        high = tuple(
            min((v for j, v in fixed.items() if j <= i), default=N - 2 + k)
            for i in missing
        )
        t = 2 * d + 4 * k - sum(b)
        if not sum(low) <= t <= sum(high):
            continue
        for x in range(low[0], high[0] + 1):
            for y in range(low[1], min(high[1], x) + 1):
                z = t - x - y
                if not low[2] <= z <= min(high[2], y):
                    continue
                dic = fixed | dict(zip(missing, (x, y, z)))
                F = tuple(dic[i] for i in range(8))
                if any(F[i] - F[i + 1] > k for i in (0, 2, 4, 6)):
                    continue
                if sum(F[2:]) > L * k:
                    continue
                out.add((F, row))
    return tuple(sorted(out))


@cache
def options(n, h):
    out = []
    for row in shuffles(h):
        # a_i=n-mu4-i
        missing = tuple(i for i in range(8) if i not in row)
        pos = tuple(5 - sum(i < j for i in row) for j in missing)
        extra = sum(1 for p in pos if p == 5)
        # row j waiting for missing number b contributes n - mu_p + b
        # unselected first contributes n+1+u
        out.append((pos, extra, 4 if row[1] == 1 else 5 if row[0] == 0 else 6))
    return tuple(out)


def quick(tau, z, d, H, u, N, L, S):
    n = N - 3
    x0, x1, x2, x3, x4 = tau
    b = (max(x0, z), max(x1, z), max(x2, z), max(x3, z), x4, 0)
    if sum(b) > S:
        return False
    if 2 * d + 4 * u > 2 * (n + 1 - x4) + (L + 1) * u:
        return False
    if 2 * d + 4 * u > 2 * (n - x4) + L * u and H < 5:
        return False
    if 2 * d + 4 * u > 2 * n - x4 - b[3] + L * u and H < 4:
        return False
    G = 2 * d + 4 * u - 5 * n + S - H
    if G < 0:
        return False
    # gamma upper, F monotonicity & every missing slot.
    for positions, extra, kind in options(n, H):
        if kind == 4 and 2 * d + 4 * u > 2 * n - x4 - b[3] + L * u:
            continue
        if kind == 5 and 2 * d + 4 * u > 2 * (n - x4) + L * u:
            continue
        if G <= 3 * n + 3 + extra * (1 + u - x4) - sum(b[j] for j in positions):
            return True
    return False


@cache
def blocks(H):
    seq = []
    for I in shuffles(H):
        cnt = Counter()
        for i, j in enumerate(j for j in range(8) if j not in I):
            r = j - i - 1
            cnt[4 - max(0, r)] += 1
        kind = 0 if I[1] == 1 else 1 if I[0] == 0 else 2
        missing = tuple(j for j in range(8) if j not in I)
        seq.append((kind, cnt, tuple(missing), I))
    return tuple(seq)


def valid(h, m, Q, f, T, cut=8):
    N = 12 + h
    n = N - 3

    for do, O, H, A, low in compact(Q, m, f):
        for tau in T:
            d0 = do + 5 * N - sum(tau)
            for u in range(O + 1):
                for z in range(
                    max(0, (2 * d0 - 2 * (N - 2) - (cut - 3) * u + 3) // 4),
                    min(d0 // 2, N - tau[1], (5 * n + H - A - sum(tau) + 2 * u) // 4)
                    + 1,
                ):
                    s = A + sum(tau) + 4 * z - 2 * u
                    d = d0 - 2 * z
                    if not quick(tau, z, d, H, u, N, cut, s):
                        continue

                    lo = tuple(
                        max(tau[i], (tau[i + 1] + z) if i < 4 else 0) for i in range(5)
                    )
                    lo = tuple(j + low for j in lo)
                    if sum(lo) > s:
                        continue
                    G = 2 * d + 4 * u - 5 * n + s - H
                    for kind, cnt, missing, I in blocks(H):
                        x = 2 * d - (cut - 4) * u
                        if (
                            (kind == 0 and x > 2 * n - lo[3] - lo[4])
                            or (kind == 1 and x > 2 * (n - lo[4]))
                            or (kind == 2 and x > 2 * (n + 1 - lo[4]) + u)
                        ):
                            continue
                        if G > 3 * n + 3 + (1 + u) * (kind == 2) - sum(
                            v * lo[i] for i, v in cnt.items()
                        ):
                            continue

                        for mu in shapesRev(
                            s,
                            lo,
                            tuple(
                                n + i - j for i, j in zip(reversed(I), range(4, -1, -1))
                            ),
                        ):
                            F = [None] * 8
                            for i, j in enumerate(I):
                                F[j] = n - mu[4 - i] + j - i
                            if any(F[i] < F[j] for i, j in pairwise(I)):
                                continue
                            U = tuple(
                                next(
                                    (F[i] for i in reversed(I) if i < j),
                                    F[1] + u if F[1] is not None else n + u,
                                )
                                for j in missing
                            )
                            L = tuple(
                                next((F[i] for i in I if i > j), 0) for j in missing
                            )
                            if G < sum(L) or G > sum(U):
                                continue
                            if (
                                sum(
                                    F[i] if F[i] is not None else U[missing.index(i)]
                                    for i in range(2)
                                )
                                < x
                            ):
                                continue

                            F = survive(
                                tuple(n - i for i in reversed(mu)), d, H, u, N, cut
                            )
                            if F:
                                yield do, O, H, A, tau, u, z, mu, F


@lru_cache(150000)
def shapesRev(s, lo, hi):
    if s < sum(lo) or s > sum(hi):
        return ()
    if not lo:
        return ((),)
    return tuple(
        (k,) + w
        for k in range(lo[0], hi[0] + 1)
        for w in shapesRev(s - k, lo[1:], tuple(min(k, j) for j in hi[1:]))
    )


def stripped(h, m, s, r, upper):
    # At h=0 a single species of currents has a constant representative.
    N = 12 + h
    if not h and (s or r) and not (s and r):
        if r:
            A = {first.complementary((r, r, r, r, 0))}
        else:
            A = {
                first.complementary((s - i, s - i, i, i, 0)) for i in range(s // 2 + 1)
            }
    else:
        A = first.targets(h, s, r)
    if upper and m >= 9:
        A = {
            v
            for w in A
            for v in first.tr.horizontalstrip(w)
            if (m + sum(w) - sum(v)) % 2 == 1
        }
    elif upper and m == 8:
        A = {v for w in A for v in first.tr.shrink(w, 1)}
    return {tuple(N - x for x in reversed(w)) for w in A}


def groups(h):
    N = 12 + h
    for upper in (False, True):
        for r in range(3):
            for s in range(5):
                q = 27 - h + upper - 2 * s - 4 * r
                if q < 19:
                    continue
                for m in range(7, 13) if upper else range(1, 10, 2):
                    if not compact(q, m, upper):
                        continue
                    A = stripped(h, m, s, r, upper)
                    T = {v for a in A for v in first.grow(a, None, N)}
                    C = {x[4] for x in valid(h, m, q, upper, sorted(T))}
                    if not C:
                        continue
                    U = {a for tau in C for a in first.tr.horizontalstrip(tau)} & A
                    if U and (upper or r):
                        assert not paired_check(q, N, m, upper, U), (
                            h,
                            s,
                            r,
                            m,
                            upper,
                            U,
                        )
                        continue
                    if U:
                        yield (
                            ("upper" if upper else "second"),
                            m,
                            s,
                            r,
                            {tuple(N - x for x in reversed(a)) for a in U},
                        )
                first.clear()
    first.clear()


@cache
def paired(N, H, d0):
    # The earlier filtration by the full marked cost keeps paired lengths.
    A = set()
    for chosen in shuffles(H):
        assert chosen[0] <= 1
        for t in combinations_with_replacement(range(N - 1), 4):
            row = tuple(t[3 - i // 2] + r - i + 3 for r, i in enumerate(chosen))
            if row[0] <= N and sum(row) - 15 + H - sum(t) == d0:
                A.add(row)
    return A


def paired_check(q, N, m, upper, U):
    T = {v for a in U for v in first.grow(a, None, N)}
    V = {tuple(N - x for x in reversed(v)) for v in T}
    for ell in range(17, 22):
        for j in range(10):
            budget = q - 19 - j - 2 * (ell - 17)
            for k in range(3):
                for zz in range(min(5, budget) + 1 if upper else 1):
                    for charge in range(budget - zz + 1):
                        for ws in words(charge):
                            y = 2 * m + 2 + j - k - 2 * zz - sum(t for p, a, t in ws)
                            if not 0 <= y <= 10:
                                continue
                            for O in range(budget - zz - charge + 1):
                                H = budget - zz - charge - O
                                for lengths in combinations_with_replacement(
                                    (1, 2, 3), O
                                ):
                                    d0 = (
                                        q
                                        - ell
                                        - j
                                        - m
                                        + k
                                        - sum(p - 1 for p, a, t in ws)
                                        - sum(lengths)
                                        + O
                                    )
                                    for row in paired(N, H, d0):
                                        for b in range((y + 1) // 2, min(5, y) + 1):
                                            columns = tuple(
                                                sorted(
                                                    lengths
                                                    + (zz, b, y - b)
                                                    + tuple(p for p, a, t in ws)
                                                )
                                            )
                                            if V & first.pieri(row, columns):
                                                return True
    return False


def third():
    for h, u in ((0, 1), (0, 2), (1, 1)):
        N = 12 + h
        m = 8 + u
        A = stripped(h, m, 0, 0, True)
        T = {v for a in A for v in first.grow(a, None, N)}
        C = list(valid(h, m, 27 - h, True, sorted(T)))
        print("third", h, m, len(A), len(T), len(C))
        assert not C
        first.clear()

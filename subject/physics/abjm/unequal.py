"""Two-node index with unequal ranks. Keep the two SU(2) traces independent.

Powers are measured above the minimum allowed by the matter centre alone.
Exact integer character evaluations, all magnetic signs, no chiral quotient.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd


def clean(c):
    return {k: v for k, v in c.items() if v}


def negative_sum(values):
    return sum(-m for m in values if m < 0)


def partitions(n, length, bound=None):
    """Nonincreasing positive parts with at most length terms."""
    if not n:
        yield ()
    elif length > 0:
        for i in range((n + length - 1) // length, 1 + min(n, bound or n)):
            for rest in partitions(n - i, length - 1, i):
                yield (i, *rest)


def flux(total, neg, rank):
    for a in partitions(neg, rank):
        for b in partitions(total + neg, rank - len(a)):
            yield tuple(
                sorted((*(-j for j in a), *b, *((0,) * (rank - len(a) - len(b)))))
            )


def energy(u, v):
    return sum(abs(i - j) for i in u for j in v) - sum(
        abs(i - j) for row in (u, v) for i, j in combinations(row, 2)
    )


def cut_cost(u, v, level, k):
    """Lower bound from *all* integer cuts, without choosing near-minimal fluxes."""
    crossings = 0
    for sign in (1, -1):
        for j in range(1, max(map(abs, u + v)) + 1):
            a = level * sum(sign * i for i in u if sign * i >= j)
            b = k * sum(sign * i for i in v if sign * i >= j)
            crossings += abs(a - b)
    return max(crossings, level * negative_sum(u), k * negative_sum(v))


@lru_cache(2048)
def vector(flux, bound):
    """One Vandermonde for each unbroken group, then both broken roots."""
    n = len(flux)
    groups = [tuple(i for i in range(n) if flux[i] == m) for m in sorted(set(flux))]
    terms = Counter()
    for block in product(*(permutations(g) for g in groups)):
        perm = sum(block, ())
        power = tuple(p - i for i, p in enumerate(perm))
        terms[0, power] += (-1) ** sum(i > j for i, j in combinations(perm, 2))
    for i, j in permutations(range(n), 2):
        gap = abs(flux[i] - flux[j])
        if not 0 < gap <= bound:
            continue
        for (d, row), c in list(terms.items()):
            if d + gap <= bound and c:
                s = list(row)
                s[i] += 1
                s[j] -= 1
                terms[d + gap, tuple(s)] -= c
    return clean(terms)


def symmetric(trace, count):
    a, b = 1, trace
    for _ in range(count):
        a, b = b, trace * b - a
    return a


@lru_cache(1024)
def matter(gap, bound, charge, A, B):
    # Subtract half the net flow from the exponent. Only A at gap 0 can be free.
    table = {(0, 0): 1}
    for sign, scalar, other in [(1, A, B), (-1, B, A)]:
        for fermion in (0, 1):
            start = gap + int(sign < 0) + fermion
            for w in range(start, bound + 1, 2):
                following = Counter()
                for (p, d), c in table.items():
                    cap = (bound - d) // w if w else charge + bound
                    for j in range(1 + min(cap, 2 if fermion else cap)):
                        coeff = (1, -other, 1)[j] if fermion else symmetric(scalar, j)
                        following[p + sign * j, d + w * j] += c * coeff
                table = clean(following)
    out = {}
    for (p, d), c in sorted(table.items()):
        if -bound <= p <= charge + bound:
            out.setdefault(p, []).append((d, c))
    return out


def integrate(u, v, level, k, bound, A=2, B=2):
    """Constant term at ONE sorted pair of flux arrays, excluding bare energy."""
    charge = level * sum(u)
    assert charge == k * sum(v) >= 0
    n, t = len(u), len(v)
    mats = [matter(abs(i - j), bound, charge, A, B) for i in u for j in v]
    result = Counter()

    @lru_cache(30000)
    def transfer(cell, left, right, available):
        reverse = max(negative_sum(left), negative_sum(right))
        if reverse > available:
            return {}
        # Dot the outstanding electric currents with their fluxes. Each
        # matter transfer can pay at most its gap toward this signed sum.
        imbalance = sum(m * p for m, p in zip(u, left, strict=True)) - sum(
            m * p for m, p in zip(v, right, strict=True)
        )
        if abs(imbalance) + reverse > available:
            return {}
        if cell == n * t:
            assert not any(left + right)
            return {0: 1}
        i, j = divmod(cell, t)
        ans = Counter()
        table = mats[cell]
        if i == n - 1:
            possible = (right[j],)
        elif j == t - 1:
            possible = (left[i],)
        else:
            possible = range(-available, min(left[i], right[j]) + available + 1)
        for p in possible:
            if j == t - 1 and p != left[i]:
                continue
            l = left[:i] + (left[i] - p,) + left[i + 1 :]
            r = right[:j] + (right[j] - p,) + right[j + 1 :]
            for d, c in table.get(p, ()):
                if d > available:
                    break
                for e, b in transfer(cell + 1, l, r, available - d).items():
                    ans[d + e] += c * b
        return clean(ans)

    def roots(row, coupling, sign):
        for (d, shift), c in vector(row, bound).items():
            current = tuple(
                coupling * m + sign * j for m, j in zip(row, shift, strict=True)
            )
            if d + negative_sum(current) <= bound:
                yield d, current, c

    for (d, l, c), (e, r, b) in product(roots(u, level, -1), roots(v, k, 1)):
        if d + e <= bound:
            for w, x in transfer(0, l, r, bound - d - e).items():
                result[d + e + w] += c * b * x
    transfer.cache_clear()
    return clean(result)


def sector(N1, N2, level, k, m, depth, A=2, B=2, details=False):
    """Coefficients at offsets 0..depth from the cut bound. m is positive."""
    g = gcd(level, k)
    d = N2 - N1
    assert m > 0 and level > k > 0 and -level < d <= k
    assert level <= 2 * k or d <= 1
    t1, t2 = k * m // g, level * m // g
    answer = Counter()
    hits = {}
    # For level>2k use only the elementary estimate P >= k v for v >= u.
    positive = (2 * k if level <= 2 * k else k) + 2 * (1 - d)
    for diff in range(-(depth // (2 * (level + d))), depth // positive + 1):
        # diff = v-u, for u,v the negative flux magnitudes.
        cap = depth + 2 * (d - 1) * diff
        for a in range(max(0, -diff), cap // level + 1):
            b = a + diff
            if max(level * a, k * b) + abs(level * a - k * b) > cap:
                continue
            for u, v in product(flux(t1, a, N1), flux(t2, b, N2)):
                base = energy(u, v) - (1 - d) * (t2 - t1)
                available = depth - base
                if available < cut_cost(u, v, level, k):
                    continue
                value = integrate(u, v, level, k, available, A, B)
                if value:
                    assert base + min(value) >= 0
                    hits[u, v] = {base + w: c for w, c in value.items()}
                    answer.update(hits[u, v])
    if details:
        print("flux contributions", hits)
    return tuple(answer[w] for w in range(depth + 1))


def test():
    # These cases recompute the complete published U(2) tails by a different
    # flux cutoff, a single Vandermonde and a different recursion over matter.
    for level, k, m, expected in (
        (2, 1, 1, (1, 0, -3, 20, -5, -36, 157)),
        (2, 1, 2, (1, 0, 0, 0, -3)),
        (4, 2, 1, (1, 0, -3, 16)),
        (3, 1, 1, (0, 0, 0, 2)),
    ):
        actual = sector(2, 2, level, k, m, len(expected) - 1)
        print("U(2) pair", level, -k, "m", m, "relative coefficients", actual)
        assert expected == actual
    tests = 0
    for N1, N2 in product(range(1, 5), repeat=2):
        for ell, h, m in (
            (1, 1, 1),
            (1, 1, 2),
            (1, 2, 1),
            (2, 1, 1),
            (2, 2, 1),
            (2, 1, 2),
            (3, 1, 1),
        ):
            k = h * ell
            if not -k - h < N2 - N1 <= k:
                continue
            if N1 * N2 > 12 and m * h * ell >= 3:
                continue
            for A, B in ((2, 2), (3, 5), (1, -2)):
                leading = int(N1 >= ell and N2 >= ell + 1)
                meson = int(N1 > ell and N2 > ell + 1) * A * B
                out = sector(N1, N2, k + h, k, m, 1, A, B)
                assert out == (leading, meson), (N1, N2, k, h, m, A, B, out)
                tests += 1
    print("First two coefficients, independent flavour traces:", tests, "tests")
    for N1, N2, level, k in (
        (3, 2, 2, 1),
        (3, 4, 3, 2),
        (2, 3, 3, 2),
        (2, 4, 4, 2),
        (3, 2, 5, 2),
    ):
        print(
            "ranks and levels",
            N1,
            N2,
            level,
            -k,
            "(A,B)=(3,5)",
            sector(N1, N2, level, k, 1, 2, 3, 5),
        )
    # A rank-changing pair related by the first positive-level step.
    for A, B in ((2, 2), (3, 4)):
        left = sector(2, 2, 2, 1, 1, 3, A, B)
        right = sector(2, 4, 3, 2, 1, 3, A, B)
        print("ranks (2,2) -> (2,4) at traces", A, B, left, right)
        assert left == right


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    test()

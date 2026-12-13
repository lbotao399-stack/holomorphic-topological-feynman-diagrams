"""Exact checks of the ideal counts, two character calculations and nested contours."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import comb, factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "code"))
from holography import giant


def rows(d):
    # Use the box partitions in the linear complex directly.
    previous = Counter()
    surviving = Counter()
    for k in range(1, d + 1):
        strand = Counter()
        for u in range(k, d + 1):
            for parts in combinations_with_replacement(range(k), u - k):
                strand[u, k * k + 2 * (u - k + sum(parts))] += 1
        if k == 1:
            strand[1, 1] -= 1
        for (u, j), a in previous.items():
            strand[u, j + 1] -= a
        assert all(a >= 0 for a in strand.values())
        previous = +strand
        for u in range(k, d + 1):
            direct = Counter(2 * u - 1 + sum(A) for A in combinations(range(3, 2 * u - 1, 2), k - 1))
            if u == 1:
                direct.clear()  # vacuum cancellation
            assert direct == Counter({j: a for (r, j), a in previous.items() if r == u})
        for D in range(1, d + 1):
            poly = Counter()
            for (u, j), a in previous.items():
                if u <= D:
                    poly[j] += a
            assert poly == Counter(sum(A) for A in combinations(range(3, 2 * D, 2), k))
            assert sum((-1) ** j * a for j, a in poly.items()) == sum(
                (-1) ** i * comb(D, i) for i in range(k + 1)
            )
        surviving[k] = sum(previous.values())
    return {"maximum_rectangle_index": d, "ideal_copies_at_each_k": list(surviving.values())}


@cache
def parts(n, cap):
    if n == 0:
        return ((),)
    return tuple((i,) + p for i in range(1, min(n, cap) + 1) for p in parts(n - i, i))


@cache
def character(lam, cycles):
    if not cycles:
        return int(not lam)
    # Move one occupied Frobenius position down by the first cycle length.
    total = 0
    for i, m in enumerate(lam):
        j = i
        x = m - cycles[0]
        while j + 1 < len(lam) and lam[j + 1] > x + 1:
            j += 1
            x += 1
        if x < 0 or (j + 1 < len(lam) and lam[j + 1] == x + 1):
            continue
        rest = lam[:i] + tuple(a - 1 for a in lam[i + 1 : j + 1]) + (x,) + lam[j + 1 :]
        total += (-1) ** (j - i) * character(tuple(a for a in rest if a), cycles[1:])
    return total


def transpose(p):
    return tuple(sum(a >= b for a in p) for b in range(1, max(p, default=0) + 1))


def pairs(n, N, s):
    # Equation (8) of the original comparison, in unrestricted external dimension.
    size = n - s * (N + s)
    for i in range(size + 1):
        for a in parts(i, s):
            for b in parts(size - i, s):

                def expand(x, y):
                    high = transpose(x)
                    return tuple(s + c for c in high) + (s,) * (N + s - len(high)) + y

                yield expand(a, b), expand(b, a)


def characters(L, N, s):
    f = giant.letter_index_unrefined(L)
    words = [-a for a in giant.dual_letter_index_unrefined(L)]
    out = [0] * (L + 1)
    top = [0] * (L + 1)
    pair_count = 0
    for n in range(s * (N + s), L // 2 + 1):
        dim = factorial(n)
        shapes = parts(n, n)
        active = {lam: comb(sum(a > i for i, a in enumerate(lam[N:])), s) for lam in shapes}
        active = {lam: a for lam, a in active.items() if a}
        endpoints = tuple(pairs(n, N, s))
        pair_count += len(endpoints)
        contributions = [[0] * (L + 1) for j in range(2)]
        for rho in shapes:
            mass = dim // prod(i**m * factorial(m) for i, m in Counter(rho).items())
            values = (
                (-1) ** s * sum(a * character(lam, rho) ** 2 for lam, a in active.items()),
                (-1) ** (n - N * s) * sum(character(a, rho) * character(b, rho) for a, b in endpoints),
            )
            for arr, value, letter in zip(contributions, values, (f, words)):
                if value == 0:
                    continue
                series = {0: mass * value}
                remaining = L - 2 * n
                for i in rho:
                    term = Counter()
                    for level, c in series.items():
                        for v in range(2, 3 + (remaining - level) // i):
                            if letter[v]:
                                term[level + i * (v - 2)] += c * letter[v]
                    series = term
                for a, c in series.items():
                    arr[a + 2 * n] += c
        for arr, c in zip((out, top), contributions):
            for level, x in enumerate(c):
                assert x % dim == 0
                arr[level] += x // dim
    assert out == giant.ser_mul1(giant.Z_inf(L), top, L)
    return top, pair_count


def vector(shape, i, j):
    return tuple(int(i == a) - int(j == a) for a in range(2 * shape))


def add(a, b, m=1):
    return tuple(x + m * y for x, y in zip(a, b))


def high_cost(s, cap, dual):
    # All positive-cost factors. Cost = level + total mu power - total nu power.
    zero = (0,) * (2 * s)
    states = {(0, 0, zero): 1}
    factors = Counter()
    for i in range(2 * s):
        for j in range(2 * s):
            x = vector(s, i, j)
            for level, c in enumerate(dual):
                cost = level + 2 * sum(x[:s])
                if c and 0 < cost <= cap:
                    factors[cost, level, x] += c * (-1) ** ((i < s) != (j < s))
    # Squared Cauchy denominator.
    for i in range(s):
        for j in range(s, 2 * s):
            factors[2, 0, vector(s, i, j)] += 2
    for (dt, dl, x), c in sorted(factors.items(), reverse=True):
        out = Counter(states)
        for (t, l, u), v in states.items():
            for m in range(1, (cap - t) // dt + 1):
                weight = comb(c + m - 1, m) if c > 0 else (-1) ** m * comb(-c, m)
                if weight:
                    out[t + m * dt, l + m * dl, add(u, x, m)] += v * weight
        states = {a: b for a, b in out.items() if b}
    return states


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def divide(r, b):
    if len(b) == 1:
        if 0 <= r <= b[0]:
            yield (r,)
        return
    for a in range(min(r, b[0]) + 1):
        for xs in divide(r - a, b[1:]):
            yield (a,) + xs


@cache
def zero_cost(a, b):
    # Matrix of nonnegative integers with row sums a, column sums b.
    # Level two and exponent nu_j/mu_i give the coefficient binom(m+2,2).
    if min(a + b) < 0:
        return 0
    assert sum(a) == sum(b)
    if len(a) == 1:
        return prod(comb(i + 2, 2) for i in b)
    return sum(
        prod(comb(i + 2, 2) for i in x) * zero_cost(a[1:], tuple(sorted(add(b, x, -1))))
        for x in divide(a[0], b)
    )


@cache
def alternating(k, u):
    # One Weyl alternant per alphabet suffices by symmetry.
    return tuple(
        (tuple(sorted(x + i - j for i, (x, j) in enumerate(zip(u, p)))), sign(p))
        for p in permutations(range(k))
    )


def contour(N, s, cap):
    leading = 2 * s * (N + s)
    length = leading + cap
    if s == 1:
        return giant.G1(N, length)
    dual = giant.dual_letter_index_unrefined(length)
    assert dual[:3] == [0, 0, -3]
    out = [0] * (length + 1)
    for (cost, l, u), v in high_cost(s, cap, dual).items():
        left = tuple(N + s + x for x in u[:s])
        right = tuple(N + s - x for x in u[s:])
        assert l + 2 * sum(left) == leading + cost
        for a, sa in alternating(s, left):
            for b, sb in alternating(s, right):
                out[leading + cost] += (-1) ** s * sa * sb * v * zero_cost(a, b)
    return out


def main():
    L = 33
    report = {"rows": rows(16), "character_through": L, "index": []}
    for N in range(3):
        complete = [1] + [0] * L
        for s in range(1, 5):
            start = 2 * s * (N + s)
            if start > L:
                continue
            index, count = characters(L, N, s)
            cap = min(L - start, (0, L, 6, 3, 1)[s])
            direct = contour(N, s, cap)
            assert direct == index[: len(direct)]
            assert not any(index[:start]) and index[start]
            report["index"].append(
                {
                    "rank": N,
                    "strand": s,
                    "endpoint_pairs": count,
                    "contour_through": start + cap,
                    "start": start,
                    "coefficients": index[start:],
                }
            )
            complete = [x + y for x, y in zip(complete, index)]
        total = giant.ser_mul1(giant.Z_inf(L), complete, L)
        assert total == ([1] + [0] * L if N == 0 else giant.Z_U(N, L))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

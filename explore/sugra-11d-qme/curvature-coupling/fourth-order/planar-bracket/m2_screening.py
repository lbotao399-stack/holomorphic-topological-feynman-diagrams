"""Screening kernel on the two-sheet algebra by charge and oscillator level."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb, factorial, prod

from flint import fmpq as Q
from flint import fmpq_mat, fmpq_mpoly_ctx

MAX = 10
K = 6


@cache
def parts(n, cap=MAX + 2 * K + 3):
    if n == 0:
        return ((),)
    if n < 0 or cap == 0:
        return ()
    return tuple((j,) + p for j in range(min(cap, n), 0, -1) for p in parts(n - j, j))


@cache
def exp_terms(n, sign):
    """Complete coefficient of exp(sign * sum K_{-j} z^j/j)."""
    return {
        p: Q(sign ** len(p), prod(j**k * factorial(k) for j, k in Counter(p).items()))
        for p in parts(n)
    }


@cache
def mode(m, n, sign):
    """S_0 for sign=1 and the z^0 term of the inverse field for sign=-1."""
    degree = n - m - 1 if sign == 1 else n + m
    if min(degree, n) < 0:
        raise ValueError((m, n, sign))
    order = {p: i for i, p in enumerate(parts(degree))}
    mat = fmpq_mat(len(order), len(parts(n)))
    for col, p in enumerate(parts(n)):
        count = Counter(p)
        for selection in product(*(range(k + 1) for k in count.values())):
            left = tuple(
                j for j, k in zip(count, selection, strict=True) for _ in range(k)
            )
            coefficient = prod(
                comb(v, k) * (-sign) ** (v - k)
                for v, k in zip(count.values(), selection, strict=True)
            )
            for q, c in exp_terms(degree - sum(left), sign).items():
                row = order[tuple(sorted(q + left, reverse=True))]
                mat[row, col] += c * coefficient
    return mat


def composition(m, n, s, t):
    r = m + s
    j = n - m - 1 if s == 1 else n + m
    end = j - r - 1 if t == 1 else j + r
    if min(j, end) < 0:
        return fmpq_mat(len(parts(end)), len(parts(n)))
    return mode(r, j, t) * mode(m, n, s)


def count_fermions():
    # Separate occupation of the two strict negative-mode towers.
    limit = MAX + K * (K + 1) // 2
    counts = Counter({(0, 0): 1})
    for j in range(1, limit + 1):
        for charge in (-1, 1):
            counts.update(
                {
                    (m + charge, n + j): v
                    for (m, n), v in counts.items()
                    if n + j <= limit
                }
            )
    return counts


def test_kernel():
    counts = count_fermions()
    total = 0
    for m in range(-K, K + 1):
        result = []
        for n in range(MAX + 1):
            size = len(parts(n))
            # The two homotopy products can reach large auxiliary levels.
            rank = mode(m, n, 1).rank() if n - m - 1 >= 0 else 0
            dim = size - rank
            assert dim == counts[m, n + m * (m + 1) // 2]
            assert bool(dim) == (n >= max(0, -m) and (m, n) != (0, 1))
            if n == max(0, -m):
                assert dim == 1
            result.append(dim)
            if n <= 5 and abs(m) <= 4:
                sq = composition(m, n, 1, 1)
                assert not sq
                hom = composition(m, n, 1, -1) + composition(m, n, -1, 1)
                assert hom == fmpq_mat(
                    [[int(i == j) for i in range(size)] for j in range(size)]
                )
                total += 1
        print("relative charge", m, "kernel dimensions", *result)
    print("nilpotence and homotopy", total)


def det_check():
    ctx = fmpq_mpoly_ctx.get([f"k{i}" for i in range(1, MAX + 1)])
    x = ctx.gens()
    # D=-a K. Evaluate the determinants with the common factor (-a)^l removed.
    for l in range(MAX + 1):
        indices = list(range(l))

        @cache
        def minor(columns, l=l):
            if not columns:
                return ctx.constant(1)
            i = l - len(columns)
            out = ctx.constant(0)
            for k, j in enumerate(columns):
                if j <= i + 1:
                    entry = x[i - j] if j <= i else -j
                    out += (-1) ** k * entry * minor(columns[:k] + columns[k + 1 :])
            return out

        P = minor(tuple(indices))
        M = mode(-l - 1, 0, 1)
        image = sum(
            M[i, 0] * prod((x[k - 1] for k in p), start=ctx.constant(1))
            for i, p in enumerate(parts(l))
        )
        assert P == factorial(l) * image
        minor.cache_clear()
    print("determinants and shifted vacuum through", MAX)


if __name__ == "__main__":
    assert __debug__
    det_check()
    test_kernel()

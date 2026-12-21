"""Exact trace, translation and closed-current matrices on multilinear jet symbols."""

from functools import cache
from itertools import combinations, permutations, product
from math import comb

from flint import fmpz_mat


def canonical(word):
    """A bit mask records which coordinate derivatives act on one letter."""
    s = word.index(min(word))
    return word[s:] + word[:s], (-1) ** (s * (len(word) - 1))


@cache
def words(labels, r):
    rows = []
    if 1 <= r <= len(labels):
        for assign in product(range(r), repeat=len(labels)):
            if len(set(assign)) != r:
                continue
            w = [0] * r
            for i, j in zip(labels, assign):
                w[j] |= 1 << i
            if w[0] == min(w):
                rows.append(tuple(w))
    return rows


@cache
def basis(n, r, i):
    """Coordinate labels in the exterior factor, followed by the cyclic jet word."""
    if i < 0:
        return {}
    out = {}
    for ext in combinations(range(n), i):
        labels = tuple(k for k in range(n) if k not in ext)
        for w in words(labels, r):
            out[ext, w] = len(out)
    return out


@cache
def differential(n, r):
    src, dst = basis(n, r, 0), basis(n, r + 1, 0)
    mat = fmpz_mat(len(dst), len(src))
    for (_, w), c in src.items():
        for j, x in enumerate(w):
            y = (x - 1) & x
            while y:
                v, sign = canonical(w[:j] + (y, x ^ y) + w[j + 1 :])
                mat[dst[(), v], c] += (-1) ** (j + 1) * sign
                y = (y - 1) & x
    return mat


@cache
def koszul(n, r, i):
    src, dst = basis(n, r, i), basis(n, r, i - 1)
    mat = fmpz_mat(len(dst), len(src))
    for (ext, w), c in src.items():
        for j, s in enumerate(ext):
            for k, x in enumerate(w):
                v, sign = canonical(w[:k] + (x | (1 << s),) + w[k + 1 :])
                mat[dst[ext[:j] + ext[j + 1 :], v], c] += (-1) ** j * sign
    return mat


@cache
def generators(n, r, i):
    """Wedge r first derivatives, then scatter every remaining derivative."""
    dst = basis(n, r, i)
    if not dst:
        return fmpz_mat(0, 0)
    mat = fmpz_mat(len(dst), comb(n, i) * comb(n - i, r))
    c = 0
    for ext in combinations(range(n), i):
        for selected in combinations([j for j in range(n) if j not in ext], r):
            free = set(range(n)) - set(selected) - set(ext)
            for perm in permutations(selected):
                sign = (-1) ** sum(
                    x > y for j, x in enumerate(perm) for y in perm[j + 1 :]
                )
                for order in product(range(r), repeat=len(free)):
                    w = [1 << j for j in perm]
                    for s, t in zip(sorted(free), order):
                        w[t] |= 1 << s
                    v, rotation = canonical(tuple(w))
                    mat[dst[ext, v], c] += sign * rotation
            c += 1
    return mat


def concatenate(left, right):
    assert left.nrows() == right.nrows()
    out = fmpz_mat(left.nrows(), left.ncols() + right.ncols())
    for offset, mat in ((0, left), (left.ncols(), right)):
        for i in range(mat.nrows()):
            for j in range(mat.ncols()):
                out[i, offset + j] = mat[i, j]
    return out


def check(n, r):
    q = differential(n, r)
    incoming = differential(n, r - 1)
    t = generators(n, r, 0)
    assert (q * incoming).is_zero() and (q * t).is_zero()
    assert t.rank() == comb(n - 1, r - 1)
    assert (
        concatenate(incoming, t).rank()
        == incoming.rank() + t.rank()
        == q.ncols() - q.rank()
    )
    quotient_ranks = [0]
    hom = []
    for i in range(1, n - r + 2):
        k = koszul(n, r, i)
        prev = generators(n, r, i - 1)
        assert (koszul(n, r, i - 1) * k).is_zero()
        assert concatenate(prev, k * generators(n, r, i)).rank() == prev.rank()
        quotient_ranks.append(concatenate(prev, k).rank() - prev.rank())
        if i <= n - r:
            hom.append(k.ncols() - k.rank() - koszul(n, r, i + 1).rank())
            assert hom[-1] == int(i + r == n)
    for i in range(1, n - r + 1):
        assert (
            len(basis(n, r, i)) - generators(n, r, i).rank()
            == quotient_ranks[i] + quotient_ranks[i + 1]
        )
    print(
        "weight",
        n,
        "length",
        r,
        "words",
        q.ncols(),
        "CE rank",
        q.rank(),
        "classes",
        t.rank(),
        "positive Koszul",
        hom,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n in range(1, 6):
        for r in range(1, n + 1):
            check(n, r)
    print("all positive Koszul groups of the quotients vanish")

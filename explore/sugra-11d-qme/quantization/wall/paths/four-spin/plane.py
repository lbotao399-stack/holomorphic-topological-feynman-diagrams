"""Transport over the constant rank-four form, two horizontal directions."""

import sys
from functools import cache
from itertools import product

import numpy as np
from flint import nmod_mat

P = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
assert P in (997, 1009)
weights = (1, 3, 11, 41)


def kernel(m):
    n = m.shape[1]
    if not n or not len(m):
        return np.eye(n, dtype=np.int64)
    null, d = nmod_mat(m.tolist(), P).nullspace()
    return np.asarray(null.tolist(), dtype=np.int64)[:, :d]


@cache
def powers(r, d):
    if r == 1:
        return [(d,)]
    return [(j,) + e for j in range(d + 1) for e in powers(r - 1, d - j)]


@cache
def split(r, d, i, k):
    # Differentiation on divided powers is a row restriction.
    target = powers(r, d - k)
    pos = {a: j for j, a in enumerate(powers(r, d))}
    return [pos[a[:i] + (a[i] + k,) + a[i + 1 :]] for a in target]


@cache
def pure(r, d):
    n = len(powers(r, d))
    rows = []
    for k in range(2, min(d, r + 1) + 1):
        a = np.zeros((len(powers(r, d - k)), n), dtype=np.int64)
        for i in range(r):
            a[range(len(a)), split(r, d, i, k)] = weights[i]
        rows.extend(a)
    b = kernel(np.array(rows).reshape((-1, n)))
    # The free variables in the nullspace give coordinates.
    pick = []
    for j in range(b.shape[1]):
        pick.append(next(i for i, z in enumerate(b) if z[j] == 1 and z.sum() == 1))
    assert np.array_equal(b[pick], np.eye(len(pick), dtype=np.int64))
    return b, pick


@cache
def dd(r, d, i, k):
    m, _ = pure(r, d)
    _, out = pure(r, d - k)
    z = m[split(r, d, i, k)]
    t = z[out]
    assert np.array_equal(pure(r, d - k)[0] @ t % P, z)
    return t


@cache
def both(r, a, b):
    dim = len(pure(r, a)[1]) * len(pure(r, b)[1])
    z = np.eye(dim, dtype=np.int64)
    for k in range(2, min(a + b, r + 1) + 1):
        for h in range(max(1, k - b), min(k, a + 1)):
            g = k - h
            m = (
                sum(
                    weights[i] * np.kron(dd(r, a, i, h), dd(r, b, i, g))
                    for i in range(r)
                )
                % P
            )
            z = z @ kernel(m @ z % P) % P
            if not z.shape[1]:
                return z
    return z


@cache
def prod(r, b, i):
    # Multiplication on divided powers restores the shifted exponent.
    z = np.zeros((len(powers(r, b + 1)), len(pure(r, b)[1])), dtype=np.int64)
    z[split(r, b + 1, i, 1)] = (
        np.array([[a[i] + 1] for a in powers(r, b)]) * pure(r, b)[0]
    )
    return z % P


@cache
def ham(r, a, b, direction):
    if direction == 0:
        return sum(np.kron(dd(r, a, i, 2), prod(r, b, i)) for i in range(r)) % P
    return sum(np.kron(prod(r, a, i), dd(r, b, i, 2)) for i in range(r)) % P


def test(r, d, t):
    # j is the degree in the first direction minus the number of
    # first-direction polarizations. It is fixed in each input block.
    n = r * (r + 1) // 2
    total = inputs = 0
    for j in range(-t, d + 1):
        src = {}
        label = {}
        width = 0
        for u in product(range(2), repeat=t):
            a = j + u.count(0)
            b = d - a
            if 0 <= a <= n and 0 <= b <= n:
                z = both(r, a, b)
                if z.shape[1]:
                    src[u] = z
                    label[u] = slice(width, width + z.shape[1])
                    width += z.shape[1]
        inputs += width
        ker = np.eye(width, dtype=np.int64)
        for direction in range(2):
            for u in product(range(2), repeat=t):
                if not ker.shape[1]:
                    break
                a = j + u.count(0)
                b = d - a
                c, g = (a - 2, b + 1) if direction == 0 else (a + 1, b - 2)
                if not (0 <= c <= n + 1 and 0 <= g <= n + 1):
                    continue
                rows = (
                    len(pure(r, c)[1]) * len(powers(r, g))
                    if direction == 0
                    else len(powers(r, c)) * len(pure(r, g)[1])
                )
                eq = np.zeros((rows, width), dtype=np.int64)
                if u in src:
                    eq[:, label[u]] = ham(r, a, b, direction) @ src[u] % P
                for i, x in enumerate(u):
                    if x != direction:
                        continue
                    v = u[:i] + (1 - x,) + u[i + 1 :]
                    if v not in src:
                        continue
                    m = (
                        np.kron(dd(r, c + 1, i, 1), pure(r, g)[0])
                        if direction == 0
                        else np.kron(pure(r, c)[0], dd(r, g + 1, i, 1))
                    )
                    eq[:, label[v]] = -2 * m @ src[v] % P
                ker = ker @ kernel(eq @ ker % P) % P
        total += ker.shape[1]
    return inputs, total


def check(r):
    n = r * (r + 1) // 2
    dims = [1]
    for i in range(1, r + 1):
        dims = np.convolve(dims, [1] * (i + 1)).tolist()
    assert [len(pure(r, d)[1]) for d in range(n + 1)] == dims
    print("slots", r, "one direction", *dims)

    def dim(d):
        return sum(
            both(r, a, d - a).shape[1] for a in range(max(0, d - n), min(d, n) + 1)
        )

    print("two directions", *[dim(d) for d in range(n + 1)])
    assert all(dim(d) == 0 for d in range(n + 1, 2 * n + 1))
    bound = max(1, 2 * r - 2)
    for d in range(bound + 1, n + 1):
        for t in range(min(r, d - bound - 1) + 1):
            inputs, nullity = test(r, d, t)
            assert nullity == 0
            print(
                "degree",
                d,
                "polarizations",
                t,
                "columns",
                inputs,
                "joint kernel",
                nullity,
            )
    for f in (powers, split, pure, dd, both, prod, ham):
        f.cache_clear()


if __name__ == "__main__":
    assert __debug__
    print("prime", P)
    for r in range(1, 5):
        check(r)

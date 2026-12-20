"""Replay the ordered contact and returning crossings with integer matrices."""

from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

import numpy as np
from flint import fmpz_mat
from sympy import Rational, cancel, symbols


# All matrix products in this replay use arbitrary precision integers.
def eye(d):
    return np.eye(d, dtype=object)


def comm(a, b):
    return a @ b - b @ a


def same(a, b):
    assert np.array_equal(a, b)


def adjoint(n):
    units = eye(n * n).reshape(n, n, n, n)

    def ad(a):
        return np.kron(a, eye(n)) - np.kron(eye(n), a.T)

    return units, ad


def contact(n):
    units, ad = adjoint(n)
    basis = units.reshape(n * n, n, n)
    dual = units.swapaxes(0, 1).reshape(n * n, n, n)
    action = np.array([ad(x) for x in dual])
    degree2 = []
    degree3 = []
    for i, j in product(range(n), repeat=2):
        degree2.append(
            sum(
                ad(units[i, k]) @ ad(units[k, j]) + ad(units[k, j]) @ ad(units[i, k])
                for k in range(n)
            )
        )
        degree3.append(
            sum(
                a @ b @ c
                for k, l in product(range(n), repeat=2)
                for a, b, c in permutations(
                    (ad(units[i, k]), ad(units[k, l]), ad(units[l, j]))
                )
            )
        )

    # 2 F and 6 G in the full matrix-unit basis
    def apply(d, a):
        return (
            sum(int(c) * op for c, op in zip(a.flat, d) if c)
            if np.any(a)
            else 0 * action[0]
        )

    tests = [x for x in basis if np.trace(x) == 0] + [
        units[i, i] - units[i + 1, i + 1] for i in range(n - 1)
    ]
    for x in tests:
        fx = apply(degree2, x)
        same(apply(degree3, x), (n * n + 6) * ad(x))
        for state in tests:
            same(
                (fx @ state.ravel()).reshape(n, n),
                n * (x @ state + state @ x) - 2 * np.trace(x @ state) * eye(n),
            )
    # Six independent words with the original trace, before averaging.
    words = list(permutations(range(3)))
    count = 0
    for x, y in combinations(tests, 2):
        result = [0 * action[0] for _ in words]
        by = np.array([comm(y, b) for b in basis])
        for i in range(len(basis)):
            ax = comm(x, basis[i])
            if not np.any(ax):
                continue
            for j in range(len(basis)):
                axd = comm(ax, basis[j])
                if not np.any(axd):
                    continue
                coeff = (by * axd.T).sum(axis=(1, 2))
                for k in np.flatnonzero(coeff):
                    ops = action[i], action[j], action[k]
                    for t, (a, b, c) in enumerate(words):
                        result[t] += coeff[k] * (ops[a] @ ops[b] @ ops[c])
        total = sum(result)
        middle = result[0] + result[5]
        lie = comm(x, y)
        same(3 * middle - total, 2 * n * n * ad(lie))
        # 144 times rational part of B_2, retaining the original ordered factors.
        same(
            2 * total + 9 * comm(apply(degree2, x), apply(degree2, y)),
            8 * apply(degree3, lie) + 3 * (n * n - 4) * ad(lie),
        )
        count += 1
    if n >= 3:
        x = units[0, 0] - units[1, 1]
        y = units[0, 0] + units[1, 1] - 2 * units[2, 2]
        same(
            (comm(apply(degree2, x), apply(degree2, y)) @ y.ravel()).reshape(n, n),
            -24 * n * x,
        )
    print(f"sl{n} test pairs {count}, words {6 * count}, adjoint states {len(tests)}")


def cyclic(n):
    units, _ = adjoint(n)
    off = [(i, j) for i, j in product(range(n), repeat=2) if i != j]
    basis = [units[i, j] for i, j in off] + [
        units[i, i] - units[i + 1, i + 1] for i in range(n - 1)
    ]
    d = len(basis)

    def components(z):
        return [int(z[i, j]) for i, j in off] + [
            int(t) for t in np.cumsum(z.diagonal())[:-1]
        ]

    br = [[components(comm(x, y)) for y in basis] for x in basis]
    rows = []
    for i, j, k in combinations(range(d), 3):
        row = [0] * (d * d)
        for p, q, r in ((i, j, k), (j, k, i), (k, i, j)):
            for l, t in enumerate(br[p][q]):
                row[l * d + r] += t
        rows.append(row)
    rank = fmpz_mat(rows).rank()
    if n > 2:
        assert rank == d * d - d
    else:
        assert rank == 1
    print(
        f"sl{n} order-three cyclic: {len(rows)} x {d * d} rank {rank}, nullity {d * d - rank}"
    )


def probe(n):
    units, ad = adjoint(n)
    T = sum(
        np.kron(ad(units[i, j]), units[j, i]) for i, j in product(range(n), repeat=2)
    )
    # Embed the traceless basis and project back using the first n-1
    # diagonal entries. The full matrix representation also has a singlet.
    d = n * n - 1
    source = eye(n * n)[:d].T
    for i in range(n - 1):
        source[-1, i * n + i] = -1
    source = np.kron(source, eye(n))
    T = (T @ source)[: d * n, :]
    I = eye(d * n)

    def transpose2(m):
        return m.reshape(d, n, d, n).transpose(0, 3, 2, 1).reshape(m.shape)

    def zero(m):
        assert not np.any(m)

    zero((T - I) @ (T + I) @ (T + n * I))
    # Factor the inverse by the spectral projectors, without a chosen eigenbasis.
    xs = (1, -1, -n)
    projectors = []
    for x in xs:
        p = I
        for y in xs:
            if y != x:
                p = p @ (T - y * I) * Rational(1, x - y)
        projectors.append(p)
    same(sum(projectors), I)

    def positive(w):
        return (w * I + T) * Rational(w, w * w - 1)

    def negative_return(w):
        return sum(m * Rational(w * w - 1, w * (w + x)) for x, m in zip(xs, projectors))

    for w in range(2 * n + 1, 2 * n + 8):
        same(positive(w) @ negative_return(w), I)
        same(transpose2(positive(w)) @ transpose2(negative_return(w + n)), I)
    # Three-line equation after stripping scalars, on the full tensor cube.
    p = np.kron(
        eye(d),
        eye(n * n).reshape(n, n, n, n).transpose(1, 0, 2, 3).reshape(n * n, n * n),
    )
    t = np.kron(T, eye(n))
    s = p @ t @ p
    same(comm(t, s), comm(p, t))
    same((t @ s) @ p, p @ (s @ t))
    print(
        f"sl{n} two returns x 7, Yang-Baxter dimension {d * n * n}, channel dimensions {tuple(int(np.trace(m)) for m in projectors)}"
    )


def spectrum(n):
    # Compare the box and projector ratios as elements of Q(w), after
    # clearing common linear factors in a multiset of roots.
    from collections import Counter

    def step(counter, v):
        counter[v] += 2
        counter[v - 1] -= 1
        counter[v + 1] -= 1

    shapes = triple_count = rational = 0
    for tail in combinations_with_replacement(range(6), n - 1):
        rows = list(reversed(tail)) + [0]
        m = Rational(sum(rows), n)
        x = [rows[i] - i - m for i in range(n)]
        expected = Counter()
        expected[n] += 1
        expected[0] -= 1
        for xi in x:
            expected[n + xi - 1] += 1
            expected[n + xi] -= 1
        actual = Counter()
        actual[n] += 1
        actual[-m] += 1
        actual[n - m] -= 1
        actual[0] -= 1
        for i, r in enumerate(rows):
            for j in range(r):
                step(actual, n - m + j - i)
        assert all(actual[k] == expected[k] for k in set(actual) | set(expected))
        orbit = Counter()
        for c, a in actual.items():
            orbit[c % n] += a
        ok = not any(orbit.values())
        assert ok == (len({c % n for c in x}) == n)
        if ok:
            assert m.is_integer
            rational += 1

        # Test partial trace using hook dimensions, independently of residues.
        def dim(lam):
            return prod(
                Rational(n + j - i, r0 - j + sum(r > j for r in lam[i + 1 :]))
                for i, r0 in enumerate(lam)
                for j in range(r0)
            )

        weights = []
        for i in range(n):
            if i and rows[i - 1] == rows[i]:
                continue
            a = rows.copy()
            a[i] += 1
            weights.append((x[i], dim(a) / dim(rows)))
        assert sum(r for t, r in weights) == n
        for y in range(n + 8, 2 * n + 9):
            assert 1 - sum(r / (y + t) for t, r in weights) == prod(
                (y + t - 1) / (y + t) for t in x
            )
        shapes += 1
        for a, b, c in combinations([t for t, r in weights], 3):

            def f(v):
                return v * v / 2 + v * Rational(n, 4)

            assert (
                sum((f(t) - f(s)) ** 2 / (t - s) for t, s in [(a, b), (b, c), (c, a)])
                == (a - b) * (b - c) * (a - c) / 4
            )
            triple_count += 1
    print(f"sl{n} shapes {shapes}, rational {rational}, row triples {triple_count}")


def divided():
    x, y, z, a, b, c = symbols("x y z a b c")
    q = (a - b) ** 2 / (x - y) + (b - c) ** 2 / (y - z) + (c - a) ** 2 / (z - x)
    d = ((a - b) / (x - y) - (b - c) / (y - z)) / (x - z)
    assert cancel(q - (x - y) * (y - z) * (x - z) * d**2) == 0


if __name__ == "__main__":
    divided()
    for N in range(2, 5):
        contact(N)
        cyclic(N)
        probe(N)
    for N in range(2, 8):
        spectrum(N)

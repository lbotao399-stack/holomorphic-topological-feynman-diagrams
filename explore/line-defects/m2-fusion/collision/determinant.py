"""Finite independent checks on the signed K-block branch, epsilon_1=1."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, prod

from dunkl import add, xis, y
from spin import trim


def sign(permutation):
    return (-1) ** sum(
        t > u for k, t in enumerate(permutation) for u in permutation[k + 1 :]
    )


def det(a):
    return sum(
        sign(p) * prod(row[i] for row, i in zip(a, p))
        for p in permutations(range(len(a)))
    )


def schur(x, shape):
    # Jacobi-Trudi via complete symmetric polynomials.
    bound = sum(shape) + len(shape)
    h = [1] + [0] * bound
    for t in x:
        for d in range(1, bound + 1):
            h[d] += t * h[d - 1]
    return det(
        [
            [h[l - i + j] if l - i + j >= 0 else 0 for j in range(len(shape))]
            for i, l in enumerate(shape)
        ]
    )


def hankel(K, x, shape):
    # Use a cyclic shift on each colour. A is similar to the diagonal matrix of K-th roots.
    n = len(x)
    b = [i + ((shape + (0,) * n)[n - 1 - i]) for i in range(n)]
    answer = Counter()
    for perm in permutations(range(n)):
        for sites in product(range(n), repeat=n):
            shift = tuple(sites.count(i) % K for i in range(n))
            answer[shift] += sign(perm) * prod(
                x[sites[i]] ** (i + b[p]) for i, p in enumerate(perm)
            )
    expected = prod((v - w) ** 2 for v, w in combinations(x, 2)) * schur(x, shape)
    assert trim(answer) == trim({(1,) * n: expected})
    # The next K-1 copies contributing Delta^2 each remove the residual shift.
    assert all(all((i + K - 1) % K == 0 for i in shift) for shift in trim(answer))


def signed_orbit(K, N, bump):
    # Independent occupied monomial-colour pairs, exterior antisymmetrization.
    labels = [(i // K + (bump if i == N - 1 else 0), i % K) for i in range(N)]
    return {
        (tuple(labels[i][0] for i in p), tuple(labels[i][1] for i in p)): sign(p)
        for p in permutations(range(N))
    }


def divide_difference(p, a, b):
    # Exact polynomial division by x_a-x_b with remainder checked.
    r = Counter()
    test = Counter()
    for (e, w), c in p.items():
        v = list(e)
        for _ in range(e[a]):
            v[a] -= 1
            r[tuple(v), w] += c
            v[b] += 1
        test[tuple(v), w] += c
    assert not trim(test)
    return trim(r)


def mark_one(p, K, m):
    # First K singleton slots follow m already normalized determinant centers.
    r = Counter()
    for (e, w), c in p.items():
        if w[:K] == tuple(range(K)):
            r[(*e[:m], sum(e[m : m + K]), *e[m + K :]), w[K:]] += c
    for s in range(m + 1, len(next(iter(r))[0]) if r else m + 1):
        r = divide_difference(r, m, s)
    return trim(r)


def simultaneous(p, K, N, m):
    r = Counter()
    n = N - K * m
    for (e, w), c in p.items():
        if w[: K * m] == tuple(range(K)) * m:
            v = tuple(sum(e[a * K : a * K + K]) for a in range(m)) + e[m * K :]
            r[v, w[m * K :]] += c
    for a, b in combinations(range(m), 2):
        for _ in range(K):
            r = divide_difference(r, a, b)
    for a in range(m):
        for s in range(m, m + n):
            r = divide_difference(r, a, s)
    return trim(r)


def current(p, K, N, r, s, m):
    # Physical T_{r,s}(E^1_2) using Weyl order in the N-mK remaining sites.
    out = Counter()
    for i in range(N - K * m):
        for order in set(permutations("y" * r + "x" * s)):
            t = xis(p, i)
            for op in order:
                if op == "y":
                    # y() uses position indices. Its only permutations involve singleton sites.
                    a = Counter()
                    for (e, w), c in t.items():
                        for (v, _), u in y({(e[m:], w): c}, i, K, -1).items():
                            a[(*e[:m], *v), w] += u
                    t = trim(a)
                else:
                    t = {
                        (e[: m + i] + (e[m + i] + 1,) + e[m + i + 1 :], w): c
                        for (e, w), c in t.items()
                    }
            add(out, t, Fraction(1, comb(r + s, r)))
    return trim(out)


def main():
    count = 0
    for K in range(2, 6):
        for n in range(1, 5):
            for shape in [(), (1,), (2,), (1, 1), (2, 1), (3, 2, 1)]:
                if len(shape) <= n:
                    hankel(K, (2, -1, 4, 7)[:n], shape)
                    count += 1
    print("Hankel and Schur tests", count)
    count = checks = hits = 0
    for K, N in [(2, 4), (2, 5), (2, 6), (3, 6), (4, 5)]:
        for bump in range(3):
            p = signed_orbit(K, N, bump)
            f = p
            for m in range(1, N // K + 1):
                f = mark_one(f, K, m - 1)
                assert f == simultaneous(p, K, N, m) and f
                for a, b in combinations(range(m), 2):
                    for (e, w), v in f.items():
                        t = list(e)
                        t[a], t[b] = t[b], t[a]
                        assert f[tuple(t), w] == v
                count += 1
                for r, s in [(1, 0), (0, 2), (2, 0), (1, 1)]:
                    left = simultaneous(current(p, K, N, r, s, 0), K, N, m)
                    right = current(f, K, N, r, s, m)
                    assert left == right
                    checks += 1
                    hits += bool(left)
    print("Sequential and simultaneous determinant normalizations", count)
    print("Physical current intertwining", checks, "nonzero", hits)


if __name__ == "__main__":
    main()

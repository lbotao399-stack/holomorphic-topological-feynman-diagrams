"""Ordered edge coefficients and scalar Gaussian recursions, over the rationals."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, pairwise
from math import comb, prod
from random import Random

from bv import det, inversions, sign


def transpose(a):
    return tuple(zip(*a))


def dot(x, y):
    return sum(i * j for i, j in zip(x, y, strict=True))


def apply(a, x):
    return tuple(dot(row, x) for row in a)


def product(a, b):
    return tuple(apply(transpose(b), row) for row in a)


def scale(a, weights):
    return tuple(tuple(c * x for x in row) for c, row in zip(weights, a, strict=True))


def inverse(a):
    n = len(a)
    rows = [list(row) + [int(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [F(v, rows[i][i]) for v in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [
                    x - rows[j][i] * y for x, y in zip(rows[j], rows[i], strict=True)
                ]
    return tuple(tuple(row[n:]) for row in rows)


def incidence(edges):
    n = max(max(e) for e in edges)
    return tuple(tuple(int(i == v) - int(j == v) for v in range(n)) for i, j in edges)


def wick(word, mean, cov):
    if not word:
        return F(1)
    i = word[0]
    return mean[i] * wick(word[1:], mean, cov) + sum(
        cov[i][j] * wick(word[1:k] + word[k + 1 :], mean, cov)
        for k, j in enumerate(word[1:], 1)
    )


def scalar_elimination(lap, h, linear, word, order):
    """Polynomial integration by parts, eliminating a vertex at each step."""
    n = len(lap)
    lap = [list(row) for row in lap]
    h = list(h)
    polynomial = {(): F(1)}
    for e in word:
        update = defaultdict(F)
        for monomial, coefficient in polynomial.items():
            for v, c in enumerate(linear[e]):
                if c:
                    update[tuple(sorted((*monomial, v)))] += coefficient * c
        polynomial = update
    remaining = set(range(n))
    determinant = F(1)
    exponent = F()
    for i in order:
        remaining.remove(i)
        pivot = lap[i][i]
        determinant *= pivot
        exponent += h[i] ** 2 / pivot
        # Reduce the largest power first. The conditional mean is affine.
        while any(i in monomial for monomial in polynomial):
            update = defaultdict(F)
            for monomial, coefficient in polynomial.items():
                power = monomial.count(i)
                if not power:
                    update[monomial] += coefficient
                    continue
                rem = list(monomial)
                rem.remove(i)
                update[tuple(rem)] += coefficient * h[i] / pivot
                for v in remaining:
                    if lap[i][v]:
                        update[tuple(sorted((*rem, v)))] -= (
                            coefficient * lap[i][v] / pivot
                        )
                if power > 1:
                    rem.remove(i)
                    update[tuple(rem)] += coefficient * (power - 1) / (2 * pivot)
            polynomial = update
        for j in remaining:
            h[j] -= lap[j][i] * h[i] / pivot
            for k in remaining:
                lap[j][k] -= lap[j][i] * lap[i][k] / pivot
    return determinant, exponent, polynomial.get((), 0)


def locality():
    rng = Random(62031)
    comparisons = controls = 0
    for n in range(1, 6):
        for _ in range(3):
            edges = [(i, rng.randrange(i + 1, n + 1)) for i in range(n)]
            edges.extend(tuple(rng.sample(range(n + 1), 2)) for _ in range(3))
            b = incidence(edges)
            h = tuple(F(rng.randrange(-2, 4)) for _ in range(n))
            weights = tuple(F(rng.randrange(1, 5), rng.randrange(1, 5)) for _ in edges)
            linear = scale(b, weights)
            lap = product(transpose(b), linear)
            inv = inverse(lap)
            center = apply(inv, h)
            mean = apply(linear, center)
            cov = product(
                product(scale(linear, [F(1, 2)] * len(b)), inv), transpose(linear)
            )
            orders = [tuple(range(n))]
            if n > 1:
                orders.append(tuple(reversed(orders[0])))
            words = [
                (),
                *((e,) for e in range(len(b))),
                *((e, e) for e in range(len(b))),
            ]
            words.extend(tuple(rng.choices(range(len(b)), k=k)) for k in (3, 4, 5, 6))
            for word in words:
                expected = wick(word, mean, cov)
                for order in orders:
                    actual = scalar_elimination(lap, h, linear, word, order)
                    assert actual == (det(lap), dot(h, center), expected)
                    comparisons += 1
                if len(word) == 2:
                    e = word[0]
                    assert expected - weights[e] / 2 != actual[2]
                    controls += 1
    print(
        f"6.2 scalar integrations={comparisons}, diagonal contact controls={controls}"
    )


def cycles(b):
    """Integer null rows in the original edge order, then orient and shear."""
    m = len(b[0])
    tree = next(s for s in combinations(range(len(b)), m) if det([b[i] for i in s]))
    inv = inverse(tuple(b[i] for i in tree))
    c = []
    for f in range(len(b)):
        if f in tree:
            continue
        row = [int(e == f) for e in range(len(b))]
        for e, v in zip(tree, apply(transpose(inv), b[f]), strict=True):
            row[e] = -v
        c.append(tuple(row))
    if len(c) > 1:
        c[0] = tuple(v + 2 * w for v, w in zip(c[0], c[1], strict=True))
    assert all(not any(apply(transpose(b), row)) for row in c)
    if c and det((*transpose(b), *c)) < 0:
        c[0] = tuple(-v for v in c[0])
    return tuple(c)


def partition(edges, d, n):
    if d == 1:
        assert len(edges) == n
        yield (edges,)
        return
    for group in combinations(edges, n):
        rest = tuple(e for e in edges if e not in group)
        for other in partition(rest, d - 1, n):
            yield group, *other


def ordered(edges, h, t, rng):
    """Compare each selection before summing the edge-major heat density."""
    b = incidence(edges)
    c = cycles(b)
    d = h + t
    m, n, N = len(b[0]), len(c), len(edges)
    assert N == d * n + 1
    chi = 1 if n else det(b)
    widths = tuple(F(rng.randrange(1, 6)) for _ in edges)
    linear = scale(b, [1 / r for r in widths])
    y = [apply(linear, [rng.randrange(1, 10) for _ in range(m)]) for _ in range(h)]
    if t:
        lap = product(transpose(b), linear)
        cov_x = product(product(linear, inverse(lap)), transpose(linear))
        cov_x = scale(cov_x, [F(1, 2)] * N)
        if n:
            matrix = product(c, scale(transpose(c), widths))
            cov_c = product(product(transpose(c), inverse(matrix)), c)
            cov_c = scale(cov_c, [-F(1, 2)] * N)
        else:
            cov_c = cov_x

    @lru_cache(None)
    def minors(chosen):
        keep = [b[i] for i in range(N) if i not in chosen]
        return det(keep), det([[row[i] for i in chosen] for row in c])

    @lru_cache(None)
    def real(chosen):
        return wick(chosen, (0,) * N, cov_x), wick(chosen, (0,) * N, cov_c)

    nonzero = total = face_count = 0
    for j in range(N):
        face = 0
        for blocks in partition(tuple(e for e in range(N) if e != j), d, n):
            skip = {e: i for i, chosen in enumerate(blocks) for e in chosen}
            direct = cycle = 1
            for i, chosen in enumerate(blocks):
                a, z = minors(chosen)
                direct *= a
                cycle *= z
                if t and not i:
                    x, cov = real(chosen)
                    direct *= x
                    cycle *= cov
                else:
                    for e in chosen:
                        direct *= y[i - t][e] * (4 if t else 1)
                        cycle *= y[i - t][e]
            total += 1
            assert bool(direct) == bool(cycle)
            if not direct:
                continue
            # Order the surviving rows by direction, and columns by direction.
            remaining = [i for e in range(N) for i in range(d) if skip.get(e) != i]
            exponent = inversions(remaining) + comb(m, 2) * comb(d, 2)
            if t:
                # Explicit minus signs, radial orientation, then dt crossings.
                exponent += N - 1 + j
                exponent += sum(
                    sum(
                        skip.get(f) != k
                        for f in range(e, N)
                        for k in range(d)
                        if (f, k) > (e, i)
                    )
                    for e, i in skip.items()
                )
                assert not n % 2
                # Restore the physical heat ratio after multiplying by the target denominator.
                direct *= F(sign(h * (n // 2)), 4 ** (h * n))
            else:
                exponent += (h + 1) * j + sum(skip.values())
            direct *= sign(exponent)
            # Cycle expression, including the orientation of the omitted face.
            cycle *= sign(j + inversions([e for group in blocks for e in group]))
            cycle *= chi**d * sign(comb(h, 2) * comb(n, 2))
            if not t:
                cycle *= sign((h - 1) * comb(h * n, 2))
            assert direct == cycle, (edges, h, t, j, blocks, direct, cycle)
            face += direct
            nonzero += 1
        face_count += bool(face)
    return total, nonzero, face_count


def heat():
    rng = Random(931)
    for t in (0, 1):
        stats = []
        for d in range(1, 7):
            for edge in ((0, 1), (1, 0)):
                stats.append(ordered([edge], d - t, t, rng))
            if not t:
                edges = list(pairwise([*range(d + 1), 0]))
                rng.shuffle(edges)
                stats.append(ordered(edges, d, 0, rng))
        for n in range(1, 9):
            stats.append(
                ordered([(i % 2, 1 - i % 2) for i in range(n + 1)], 1 - t, t, rng)
            )
        for d in range(2, 5):
            edges = [(0, 1)]
            for i in (0, d - 1):
                edges.extend(pairwise([0, *range(2 + i, d + 1 + i), 1]))
            rng.shuffle(edges)
            edges = [e[::-1] if rng.randrange(2) else e for e in edges]
            stats.append(ordered(edges, d - t, t, rng))
        print(
            f"9.31 T={t} graphs={len(stats)}, selections, nonzero terms, nonzero faces={tuple(map(sum, transpose(stats)))}"
        )


def walls():
    """5.9. Direct dt minors of the signed heat forms, with bulk columns by direction."""
    edges = ((0, 1), (2, 1), (2, 0), (0, 3), (3, 2), (4, 1))
    ecount = len(edges)
    weights = tuple(F(1, e + 1) for e in range(ecount))

    @lru_cache(None)
    def data(mask):
        b = tuple(
            tuple(int(v == i) - sign((mask >> e) & 1) * int(v == j) for v in range(4))
            for e, (i, j) in enumerate(edges)
        )
        linear = scale(b, weights)
        lap = product(transpose(b), linear)
        inv = inverse(lap)
        u = det(lap) / prod(weights)
        cov = product(product(linear, inv), transpose(linear))
        return b, u, scale(cov, (F(1, 2),) * ecount), apply(linear, apply(inv, b[3]))

    bulk, u1, cov1, y = data(0)
    assert u1 == 63
    for h, times, target in (
        (0, (0, 1, 2, 5), {215: -F(12, 1505), 359: -F(24, 2513)}),
        (1, (0, 1, 2, 3), {215: F(1112, 31605), 359: F(88, 17591)}),
    ):
        coefficients = defaultdict(F)
        for mask in range(1 << ecount):
            wall, u0, cov0, _ = data(mask)
            for left in combinations(times, 2):
                right = tuple(e for e in times if e not in left)
                omitted = tuple((e, int(e in right)) for e in times)
                rows = [
                    (i, e)
                    for e in range(ecount)
                    for i in (0, 1)
                    if (e, i) not in omitted
                ]
                exponent = inversions(rows) + mask.bit_count()
                exponent += sum((e, i) > (f, k) for i, e in rows for f, k in omitted)
                a = det([wall[e] for e in range(ecount) if e not in left])
                z = det([bulk[e] for e in range(ecount) if e not in right])
                factor = cov0[left[0]][left[1]]
                factor *= y[right[0]] * y[right[1]] if h else cov1[right[0]][right[1]]
                coefficients[u0] += sign(exponent) * a * z * factor / 16
        assert set(coefficients) == {63, 215, 351, 359}
        assert {key: v for key, v in coefficients.items() if v} == target
        print(
            f"5.9 H={h} times={times}, coefficients before U factors:",
            ", ".join(f"{u} -> {coefficients[u]}" for u in sorted(coefficients)),
        )


if __name__ == "__main__":
    locality()
    heat()
    walls()

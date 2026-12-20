"""Integer M2 charges, paths, and the two ground-state tests at ranks 4 and 6."""

from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, pairwise, product
from math import comb, gcd
from pathlib import Path

spec = spec_from_file_location("zhu", Path(__file__).with_name("zhu.py"))
zhu = module_from_spec(spec)
spec.loader.exec_module(zhu)


def sector(M, r):
    # Integer multiplicity r_i of charge -c' alpha_i, r_0=r_N=0.
    N = len(r) - 1
    a = F(M, N)
    b = tuple(a * (i + 1 - N) + r[i + 1] - r[i] for i in range(N))
    weight = (
        sum(x * x for x in r) - sum(x * y for x, y in pairwise(r)) - a * sum(r)
    ) / (1 + a)
    return tuple(sorted(b)), weight


def height(M, roots):
    N = len(roots)
    a = F(M, N)
    return -zhu.ordinary([v / a for v in roots])[2] * a**2 / (1 + a)


def segments(N, M, roots, primary=False):
    a = F(M, N)
    scale = a + 1 if primary else F(1)
    available = list(roots)
    summands = []
    for j in range(1, N + 1):
        for i, v in enumerate(available):
            diff = (v - a * (j - N)) / scale
            if diff.denominator == 1:
                summands.append(diff.numerator)
                available.pop(i)
                break
        else:
            return None
    r = [0]
    for t in summands:
        r.append(r[-1] + t)
    assert r[-1] == 0 and not available
    return tuple(r)


def coprime(N, M):
    assert gcd(N, M) == 1
    points = {}
    for cycle in zhu.necklaces(N, M):
        B, R = zhu.path(N, M, [cycle])
        r = segments(N, M, B)
        assert r is not None and min(r) == 0
        assert segments(M, N, [b * F(N, M) for b in R]) is not None
        gaps = [2 * r[j] - r[j - 1] - r[j + 1] for j in range(1, N)]
        assert min(gaps) >= 0 and sum(gaps) == r[1] + r[-2] <= M
        assert (segments(N, M, B, True) is not None) == (not any(r))
        assert sector(M, r) == (B, height(M, B))
        beta = [(r[j] - r[j - 1]) * F(N, M) for j in range(1, N + 1)]
        assert zhu.fractional(beta, F(M, N), M + N) == zhu.ordinary(R) + [0] * N
        assert r not in points
        points[r] = (height(M, B), zhu.ordinary([b * F(N, M) for b in B])[2:])
    # Independently enumerate the nonnegative gaps and solve the tridiagonal system.
    found = set()
    for cuts in combinations(range(1, M + N), N - 1):
        s = [j - i - 1 for i, j in pairwise((0,) + cuts + (N + M,))][:-1]
        first = sum((N - 1 - i) * t for i, t in enumerate(s))
        if first % N:
            continue
        r = [0, first // N]
        for t in s:
            r.append(2 * r[-1] - r[-2] - t)
        assert r[-1] == 0
        found.add(tuple(r))
    assert found == points.keys()
    assert len(points) == comb(N + M, N) // (N + M)
    print(
        "coprime",
        N,
        M,
        "integral opposite-plane charges",
        len(points),
        "same-plane charges",
        1,
        "minimum",
        min(h for h, _ in points.values()),
    )
    if N == 3 and M == 4:
        for r, (h, charges) in sorted(points.items()):
            print("segments", r[1:-1], "weight", h, "monic V2,V3", *charges)


def minimum(N, M):
    g = gcd(N, M)
    n, m = N // g, M // g
    delta = (n * m * (g - 1)) % 2
    expected = F(
        N * N + M * M - N * N * M * M - g * g + 3 * g * g * delta, 24 * (N + M)
    )
    # Real minimizing differences followed by all nearest integer choices.
    x = [F(m * (N + 1 - 2 * j), 2 * n) for j in range(1, N + 1)]
    options = []
    for val in x:
        lo = val.numerator // val.denominator
        if val - lo == F(1, 2):
            options.append([lo, lo + 1])
        else:
            options.append([round(val)])
    roots = set()
    tests = 0
    for seq in product(*options):
        if sum(seq):
            continue
        r = [0]
        for v in seq:
            r.append(r[-1] + v)
        b, h = sector(M, r)
        assert h == expected
        roots.add(b)
        tests += 1
    assert len(roots) == 1
    assert tests == (comb(g, g // 2) if delta else 1)
    if N <= 8 and M <= 9:
        B = next(iter(roots))
        eig = zhu.fractional(
            [b * F(N, M) + N - j for j, b in enumerate(B, 1)], F(M, N), M + N - 1
        )
        assert not any(eig[M + 1 :])
    return tests, delta


def four_six(limit):
    seen = {}
    total = 0
    for i, j in [(3, 3), (1, 1), (3, 1)]:
        for k in range(-limit if i != j else 0, limit + 1):
            B = tuple(
                sorted(
                    [F(-9 + 2 * k + t * i, 4) for t in (-1, 1)]
                    + [F(-9 - 2 * k + t * j, 4) for t in (-1, 1)]
                )
            )
            h = F(k * k - {(3, 3): 9, (1, 1): 11, (3, 1): 10}[i, j], 5)
            assert height(6, B) == h
            r = segments(4, 6, B)
            assert sector(6, r) == (B, h)
            primary = segments(4, 6, B, True)
            residues = {(3, 3): {2, 3}, (1, 1): {1, 4}, (3, 1): {0}}[i, j]
            assert (primary is not None) == (k % 5 in residues)
            beta = [b * F(2, 3) + 4 - u for u, b in enumerate(B, 1)]
            assert not any(zhu.fractional(beta, F(3, 2), 9)[7:])
            if B in seen:
                assert h == -2 and (i, j, k) == (3, 1, 0) and seen[B] == (1, 1, 1)
            seen[B] = (i, j, k)
            total += 1
    assert len(seen) == total - 1
    print(
        "ranks 4,6 |k| <=",
        limit,
        "characters",
        len(seen),
        "three paths, unique lattice intersection h=-2",
    )


if __name__ == "__main__":
    for N, M in [(2, 3), (3, 2), (3, 4), (4, 3), (3, 5), (4, 5), (5, 6), (5, 7)]:
        coprime(N, M)
    # Bound the number of simultaneous half-integer entries in the enumeration.
    counts = Counter()
    tests = 0
    for N, M in product(range(2, 15), repeat=2):
        if gcd(N, M) > 10:
            continue
        t, delta = minimum(N, M)
        counts[delta] += 1
        tests += t
    print("minimum untied, tied", counts[0], counts[1], "realizing charges", tests)
    four_six(12)

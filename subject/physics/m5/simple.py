"""Exact real-root and membrane checks for the clean plus-reduction range."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, gcd


def roots(N, t):
    # A real affine root has finite matrix unit (i,j) and loop power r.
    # Conjugate Eij u^r by w0 u^rho and count integral inversions.
    integral = 0
    inversions = 0
    wall = 0
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            for r in range(int(i > j), N):
                if (r * t).denominator != 1:
                    continue
                integral += 1
                new_r = r + j - i
                new_i = N - 1 - i
                new_j = N - 1 - j
                if not new_r:
                    wall += 1
                if new_r < 0 or (new_r == 0 and new_i > new_j):
                    inversions += 1
    return integral, inversions, wall


def spectrum(N, M, t):
    rho = [Q(N - 1 - 2 * i, 2) for i in range(N)]
    theta = [1] + [0] * (N - 2) + [-1]
    vac = list(reversed([(1 - t) * x for x in rho]))
    top = list(reversed([(1 - t) * x + y for x, y in zip(rho, theta)]))
    for w in [vac, top]:
        assert all(w[i] < w[j] for i, j in combinations(range(N), 2))
    assert sum(x * x - y * y for x, y in zip(top, vac)) / (2 * t) == M + 1
    a = Q(M, N)
    K = t / (1 - t) ** 2
    assert K == (a + 1) / a**2
    # Reconstruct all monic zero-mode coefficients by falling factorials.
    beta = [x / (1 - t) + y for x, y in zip(top, rho)]
    assert beta == [-(a + 1) * y / a for y in theta]
    v = [1]
    for k, b in enumerate(beta):
        out = v + [0]
        for i, c in enumerate(v):
            out[i + 1] += c * (b + k + 1 - N + k - i)
        v = out
    assert v[:2] == [1, 0]
    for s in range(2, N + 1):
        expected = -K * (M + 1) * (-1) ** (s - 2) * factorial(N - 2) / factorial(N - s)
        assert v[s] == expected
    return v[2:]


def replay():
    counts = Counter()
    for N in range(2, 21):
        for M in range(N, 43):
            g = gcd(N, M)
            if g == 1:
                continue
            n = N // g
            q = (N + M) // g
            t = Q(n, q)
            tested, bad, wall = roots(N, t)
            assert (bad == 0) == (q >= N - 1)
            assert (wall > 0) == (q <= N - 1)
            assert bad == sum((N - h) * ((h - 1) // q) for h in range(1, N))
            counts["integral roots"] += tested
            if bad:
                counts["excluded pairs"] += 1
            elif n == 1:
                counts["divisible pairs"] += 1
            else:
                counts["clean pairs"] += 1
                counts["boundary pairs"] += int(q == N - 1)
                assert g * q == N + M
                assert g * q - N + 1 == M + 1
                eigenvalues = spectrum(N, M, t)
                counts["zero modes"] += len(eigenvalues)
            if (N, M) in [(4, 6), (6, 8), (6, 9), (8, 12), (8, 14), (9, 12)]:
                print("ranks", N, M, "q", q, "inversions", bad, "finite images", wall)
                if not bad:
                    print("weight", M + 1, "zero modes", *eigenvalues)
    for k in sorted(counts):
        print(k, counts[k])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    replay()

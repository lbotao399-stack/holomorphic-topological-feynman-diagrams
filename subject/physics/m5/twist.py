"""Exact affine-root sorting and top-weight replay in the two-row range."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd


def replay(N, M, counts, show=False):
    g = gcd(N, M)
    n, q = N // g, (M + N) // g
    r = N - q
    assert 2 <= r <= q + 1
    window = list(range(N))

    def entry(j):
        return window[j % N] + N * (j // N)

    def key(k):
        return k % N + q * (k // N)

    def value(k, top):
        j, i = divmod(k, N)
        return N - 1 - 2 * i + 2 * top * ((i == 0) - (i == N - 1)) - 2 * n * j

    steps = []
    for i in range(r - 1):
        for j in range(r - 1, i, -1):
            s = q + i + j
            b = s - 1
            x, y, z = (entry(p) for p in (b, s, s + 1))
            assert (x, y, z) == (q + j - 1, q + j, N + i)
            assert key(x) >= key(z) and key(y) > key(z)
            assert y % N and x + 1 == y
            for top in [0, 1]:
                assert value(y, top) < value(x, top) < value(z, top)
            window[s % N] = z - N * (s // N)
            window[(s + 1) % N] = y - N * ((s + 1) // N)
            steps.append(s % N)
    assert len(steps) == r * (r - 1) // 2
    assert sum(window) == N * (N - 1) // 2
    assert all(key(entry(i)) <= key(entry(i + 1)) for i in range(N))
    required = {i for i in range(N) if key(entry(i)) == key(entry(i + 1))}
    assert required == {(q + 2 * i) % N for i in range(r)}
    # The remaining factor v=w u^{-1} need not be left minimal.
    # Its finite axis at position i is N-1-entry(i)%N.
    positions = sorted(range(N), key=lambda j: (-key(entry(j)), j))
    f = [0] * N
    for h, i in enumerate(positions):
        f[N - 1 - entry(i) % N] = h
    assert sorted(f) == list(range(N))
    counts["nontrivial finite sorts"] += int(f != list(range(N)))
    for h in range(N - 1):
        i, j = positions[h], positions[h + 1]
        # Pull back the finite simple root along f v.
        power = key(entry(i)) - key(entry(j))
        assert power > 0 or (power == 0 and i < j)
    for i in range(N):
        # Push the integral simple root forward along f v.
        power = key(entry(i + 1)) - key(entry(i))
        left = f[N - 1 - entry(i) % N]
        right = f[N - 1 - entry(i + 1) % N]
        assert power > 0 or (power == 0 and left < right)
        if not power:
            assert entry(i) < entry(i + 1)
    for top in [0, 1]:
        assert all(value(entry(i), top) < value(entry(i + 1), top) for i in required)
        t = Q(n, q)
        after = [
            Q(value(entry(i), top), 2) - t * (Q(N - 1, 2) - key(entry(i)))
            for i in range(N)
        ]
        coords = [Q(value(i, top), 2) - t * (Q(N - 1, 2) - i) for i in range(N)]
        assert sorted(after) == sorted(coords)
    for s in reversed(steps):
        b = (s - 1) % N
        c = (s + 1) % N
        assert b in required and s not in required
        required = (required - {b, c}) | {s}
    assert required == {N - 1}
    counts["rank pairs"] += 1
    counts["integral swaps"] += len(steps)
    counts["common divisor"] = max(counts["common divisor"], g)
    counts["three equal keys"] += int(N == 2 * q + 1)
    if show:
        print(N, M, "q", q, "swaps", len(steps), "weight", M + 1 if n > 1 else "none")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    examples = {(4, 4), (8, 12), (9, 12), (10, 15), (12, 15), (15, 20), (24, 44)}
    tested = set()
    counts = Counter()
    for N in range(2, 49):
        for M in range(N, 81):
            q = (N + M) // gcd(N, M)
            if q + 2 <= N <= 2 * q + 1:
                replay(N, M, counts, (N, M) in examples)
                tested.add((N, M))
    assert examples <= tested
    for k in sorted(counts):
        print(k, counts[k])

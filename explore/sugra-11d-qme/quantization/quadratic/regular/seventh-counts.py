"""Check all three seven-letter dimensions from exterior and symmetric products."""
from collections import Counter
from functools import cache
from pathlib import Path


@cache
def exterior(species, first, second, count):
    # Coefficients of the product of (1 + u z^i y^j).
    p = [Counter() for _ in range(count + 1)]
    p[0][0, 0] = 1
    for i in range(first + 1):
        for j in range(second + 1):
            if (i, j) == (0, 0) or (species == 'A' and (i, j) == (1, 0)):
                continue
            for k in range(count, 0, -1):
                for (r, s), mult in p[k - 1].items():
                    if r + i <= first and s + j <= second:
                        p[k][r + i, s + j] += mult
    return p


@cache
def symmetric(k, i, j, minimum):
    # Logarithmic derivative in u of the product of (1 - u z^i y^j)^(-1).
    if k == 0:
        return int(i == 0 and j == 0)
    if i < 0 or j < k or i + j < k * minimum:
        return 0
    numerator = sum(
        symmetric(k - m, i - m * v, j - m * w, minimum)
        for m in range(1, k + 1)
        for v in range(i // m + 1)
        for w in range(max(1, minimum - v), j // m + 1)
    )
    assert numerator % k == 0
    return numerator // k


def dimensions(n, h):
    T = 9
    assert (2 * T - 5 + h + n) == 28
    M = 7
    Vmax = (3 * n + h - 5) // 2
    Lmax = (T + n - 1) // 2
    pmax = (T + n + 3 * M) // 2
    A, D = (exterior(s, Vmax, M + Lmax, n - 1) for s in 'AD')
    result = Counter()
    for b in range(n):
        V = Vmax - b
        W = T + n - V
        for prefix in range(min(b, 1) + 1):
            # First prefix is x l/f. Second is x y/f^p.
            for (i, j), left in A[n - b - 1].items():
                for (v, w), right in D[b - prefix].items():
                    L = j + w - M
                    if L > Lmax:
                        continue
                    spare = V - i - v - 1 + prefix
                    for p in range(max(prefix, -L), 1 + prefix * pmax):
                        c = symmetric(L + p, spare, W + p, 2 + int(p > 1))
                        if c:
                            result[L] += left * right * c
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    profiles = [dimensions(n, 15 - n) for n in range(6, 9)]
    totals = [sum(c.values()) for c in profiles]
    assert totals == [4352903, 7216319, 7505050]
    print("signed count, incoming space, middle, outgoing space")
    for L in range(-7, 9):
        print(L, *(p[L] for p in profiles))
    print("total", *totals)
    lines = Path(__file__).with_name("seventh-seven.log").read_text().splitlines()
    for line in lines:
        if line.startswith("level "):
            L, dim = map(int, line.split()[1:3])
            assert dim == profiles[1][L]
    intervals = [(-1, 4), (-7, 0), (5, 5), (6, 8)]
    for chunk, (lo, hi) in zip("\n".join(lines).split("T=")[1:], intervals, strict=True):
        dims = [list(map(int, l.split()[1:])) for l in chunk.splitlines() if l.startswith("dims ")]
        assert [sum(col) for col in zip(*dims, strict=True)] == [
            sum(row[L] for L in range(lo, hi + 1)) for row in profiles
        ]

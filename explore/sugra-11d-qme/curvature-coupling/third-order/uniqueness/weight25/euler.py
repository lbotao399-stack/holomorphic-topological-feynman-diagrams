"""Exact Laurent Euler sums at weights 5 through 25 by cyclic characters."""

from itertools import combinations, permutations
from math import comb


def add(x, y, k=1):
    return [a + k * b for a, b in zip(x, y, strict=True)]


def mul(x, y):
    # Cyclic convolution at a formal root of unity.
    n = len(x)
    out = [0] * n
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                out[(i + j) % n] += a * b
    return out


def dual(x):
    return x[:1] + x[:0:-1]


def factor(n, z):
    # Weyl denominator times its dual.
    v = [1] + [0] * (n - 1)
    for i, j in permutations(z, 2):
        v = [a - v[(k - i + j) % n] for k, a in enumerate(v)]
    return v


def types(n, w, z):
    # Complete symmetric powers of the five-dimensional character.
    cap = w // 2 + 4
    H = [[0] * n for _ in range(cap + 1)]
    H[0][0] = 1
    for i in z:
        for j in range(1, cap + 1):
            for r, x in enumerate(H[j - 1]):
                H[j][(r + i) % n] += x
    V = H[1]
    L = [0] * n
    for i, j in combinations(z, 2):
        L[(-i - j) % n] += 1
    # Odd costs use symmetric powers, even costs exterior powers.
    for i in range(1, w + 1):
        j = (i + 2) // 2
        if i % 2:
            x = add(mul(H[j + 1], V), H[j + 2], -1)
            if i == 1:
                x = add(x, L)
        else:
            x = add(mul(H[j], dual(V)), H[j - 1], -1)
            if i == 2:
                x = add(x, V)
        assert min(x) >= 0
        yield i, x


def euler(n, w, z):
    c = [[0] * n for _ in range(w + 1)]
    for i, x in types(n, w, z):
        for j in range(1, w // i + 1):
            sign = 1 if i % 2 and not j % 2 else -1
            for r, value in enumerate(x):
                c[i * j][(r * j) % n] += sign * i * value
    a = [[1] + [0] * (n - 1)]
    for k in range(1, w + 1):
        t = [0] * n
        for j in range(1, k + 1):
            t = add(t, mul(c[j], a[k - j]))
        assert not any(v % k for v in t)
        a.append([v // k for v in t])
    return a


def calculate(n, w):
    assert n > 4 + 3 * w // 5 and n != 5
    assert all(n % i for i in range(2, n))
    seen = set()
    totals = {k: [0] * n for k in range(5, w + 1, 5)}
    orbits = 0
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        images = {}
        for k in range(1, n):
            images[tuple(sorted(i * k % n for i in z))] = k
        assert not (seen & images.keys())
        seen.update(images)
        orbits += 1
        a = euler(n, w, z)
        den = factor(n, z)
        for r, bucket in totals.items():
            q = mul(den, a[r])
            for k in images.values():
                for i, v in enumerate(q):
                    bucket[(i * k) % n] -= v
    assert len(seen) * n == comb(n, 5)
    print("roots", n, "sets", len(seen), "orbits", orbits)
    result = {}
    for k, v in totals.items():
        assert len(set(v[1:])) == 1
        q, r = divmod(v[0] - v[1], n**4)
        assert not r
        print("weight", k, "digits", v[0], v[1], "Euler", q)
        result[k] = q
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    first = calculate(23, 25)
    assert first == {5: 0, 10: 0, 15: -1, 20: 8, 25: 0}
    assert calculate(29, 25) == first

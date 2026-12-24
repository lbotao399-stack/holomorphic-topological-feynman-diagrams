"""Bott rows, contractions and volume signs in the lowering test."""

from itertools import combinations, permutations


def shapes(m):
    for i in range(m + 1):
        for j in range(i + 1):
            k = m - i - j
            if 0 <= k <= j:
                yield i, j, k


def degree(shape, a, t=0, b=0):
    row = [a + 2 - i + t + (i < b) for i in range(a)] + [
        2 - i + s for i, s in enumerate(shape)
    ]
    if len(set(row)) < len(row):
        return None
    return sum(x < y for x, y in combinations(row, 2))


def missing(m, a, t, b, l):
    assert all(degree(s, a, t, b) != l for s in shapes(m)), (m, a, t, b, l)


def grass(n):
    tests = 0
    for q in range(3, 6):
        for r in range(q - 2):
            t = 5 + 2 * r - q
            u = q - 3 - r
            for b in range(r + 1):
                for d in range(u + 1):
                    if d == 0 and u == 2:
                        continue
                    missing(n - d, 2, t, b, u - d)
                    tests += 1
            if u == 2:
                missing(n - 1, 1, 0, 0, 0)
                tests += 1
            if r == 2:
                for shift in (0, 1):
                    missing(n - 1, 1, t - 2 + shift, 0, 0)
                    tests += 1
            if r == 1:
                missing(n - 1 - u, 1, t - 2, 0, 0)
                tests += 1
    return tests


def hooks(n):
    tests = 0
    for a in (1, 2):
        m = n + a - 2
        assert m >= 3 * (a + 3)
        for ell in (m, m - 1):
            found = [s for s in shapes(ell) if degree(s, a) == a]
            want = [(ell - j, int(j > 0), int(j == 2)) for j in (2, 1, 0)]
            assert found == want, (m, found)
        for j in (0, 1, 2):
            mu = m - j - 1, int(j > 0), int(j == 2)
            assert degree(mu, a, 0, 1) != a - 1
            for wedged in combinations(range(m - 1), j):
                assert any(u not in wedged for u in range(3))
                tests += 1
    return tests


def sign(p):
    return (-1) ** sum(x > y for x, y in combinations(p, 2))


def pf(a):
    return a(0, 1) * a(2, 3) - a(0, 2) * a(1, 3) + a(0, 3) * a(1, 2)


def skew():
    # Evaluate f on a basis of ker(p), then compare to the 5D Pfaffian vector.
    tests = 0
    for tail in permutations(range(-2, 3), 4):
        p = (*tail, 1)
        for s in (-1, 1, 2, 3):
            f = [
                [(j - i) * (i * j + s + i + j) ** 2 for j in range(5)] for i in range(5)
            ]

            def g(i, j, p=p, f=f):
                return f[i][j] - p[i] * f[4][j] - p[j] * f[i][4]

            v = []
            for a in range(5):
                r = [j for j in range(5) if j != a]

                def h(i, j, f=f, r=r):
                    return f[r[i]][r[j]]

                v.append(sign([a, *r]) * pf(h))
            assert pf(g) == sum(p[i] * v[i] for i in range(5))
            assert all(sum(f[i][j] * v[j] for j in range(5)) == 0 for i in range(5))
            assert all(g(i, j) == -g(j, i) for i in range(4) for j in range(4))
            tests += 1
    return tests


print("Bott exclusions", sum(grass(n) for n in range(16, 41)))
print("hook and exterior tests", sum(hooks(n) for n in range(16, 41)))
print("skew and Pfaffian tests", skew())

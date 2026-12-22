"""Translation generators for the odd orthogonal restriction at determinant nine."""

from collections import Counter
from functools import cache
from itertools import combinations

V = range(6)


@cache
def adams(w, k, d):
    ans = Counter()
    for ix in combinations(V, k):
        z = tuple(w[i] + d * (i in ix) - i for i in V)
        if len(set(z)) < 6:
            continue
        parity = sum(z[i] < z[j] for i, j in combinations(V, 2))
        beta = tuple(a + i for i, a in enumerate(sorted(z, reverse=True)))
        assert beta[-1] >= 0
        ans[beta] += (-1) ** parity
    return ans


@cache
def apply(w, k, r, exterior):
    if r == 0:
        return Counter({w: 1})
    a = Counter()
    for d in range(1, r + 1):
        for u, z in apply(w, k, r - d, exterior).items():
            for v, y in adams(u, k, d).items():
                a[v] += y * z * (-1 if exterior and d % 2 == 0 else 1)
    assert all(z >= 0 and z % r == 0 for z in a.values())
    return Counter({v: z // r for v, z in a.items() if z})


def prod(b, c, s, t):
    a = {(0,) * 6: 1}
    for k, r, f in [(3, b, 1), (5, c, 1), (3, s, 0), (5, t, 0)]:
        a0 = a
        a = Counter()
        for w, x in a0.items():
            for u, z in apply(w, k, r, f).items():
                a[u] += x * z
    return a


@cache
def quotient(b, c, D):
    a = Counter()
    for i in range(b + 1):
        for j in range(c + 1):
            if i + j < D:
                continue
            for w, x in prod(i, j, b - i, c - j).items():
                a[w] += x * (-1) ** (i + j - D)
    assert all(x >= 0 for x in a.values())
    return +a


@cache
def point(Q):
    ans = Counter()
    for a in range(6):
        for b in range(12):
            for c in range(4):
                t = 8 + 2 * b + 4 * c - Q
                d = 3 + a + t
                if t < 0 or d > b + c:
                    continue
                for w, z in quotient(b, c, d).items():
                    if w[5 - a] != t:
                        continue
                    mu = tuple(
                        x + 1 - (i > 5 - a) for i, x in enumerate(w) if i != 5 - a
                    )
                    ans[mu] += z
    return ans


def main():
    for Q in range(14, 23):
        types = point(Q)
        print(
            "degree",
            Q,
            "support",
            len(types),
            "row maxima",
            tuple(max(u[i] for u in types) for i in range(5)),
        )
    assert set(point(14)) == {(4, 3, 3, 3, 1), (4, 4, 2, 2, 2)}
    assert set(point(15)) == {(5, 5, 2, 2, 2), (4, 4, 3, 3, 2)}
    assert all(u[0] <= 5 for u in point(16))
    seen = set()
    for h in range(9):
        for r in range((8 - h) // 4 + 1):
            for s in range((8 - h - 4 * r) // 2 + 1):
                Q = 22 - h - 2 * s - 4 * r
                L = max(0, 5 - h - s - r + (h > 0))
                for w in sorted(point(Q)):
                    deficit = sum(max(0, 9 - u) for u in w[:L])
                    if deficit > s + min(L, 3) * r + 2 * (h > 0):
                        continue
                    assert r == 0
                    seen.add((h, s))
                    print("insertion", h, "currents", s, "degree", Q, "type", w)
    assert seen == {(2, 3), (3, 2), (4, 2), (5, 1), (6, 0), (6, 1), (7, 0), (8, 0)}


if __name__ == "__main__":
    assert __debug__
    main()

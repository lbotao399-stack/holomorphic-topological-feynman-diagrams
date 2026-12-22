"""Integer relations among the three-coordinate quadratic brackets."""

from collections import Counter
from itertools import combinations, product
from math import gcd


def term(a, b, c):
    yield a, b, c, 2
    if a == b:
        yield c, c, c, -1
    if a == c:
        yield b, b, b, -1


def basis(ext=0):
    return [
        (i, j, k)
        for i in range(3 * ext, 4 if ext else 3)
        for j in range(3)
        for k in range(j, 3)
        if i != j or i != k
    ]


def bracket(x, y):
    S = Counter()

    def sub(x, y, sgn):
        for a, b, c, m in term(*x):
            for d, e, f, n in term(*y):
                if a == e:
                    S[(d, *sorted([b, c, f]))] += sgn * m * n
                if a == f:
                    S[(d, *sorted([b, c, e]))] += sgn * m * n

    sub(x, y, 1)
    sub(y, x, -1)
    return Counter({k: v for k, v in S.items() if v})


def form(ext):
    X = basis(0)
    Y = basis(ext)
    tests = (
        list(product(range(len(X)), range(len(Y))))
        if ext
        else list(combinations(range(len(X)), 2))
    )
    entries = {}
    for i, j in tests:
        B = bracket(X[i], Y[j])
        H = Counter({(i, j): 1})
        while B:
            e = min(B)
            if e not in entries:
                entries[e] = (H, B)
                break
            K, D = entries[e]
            m, n = D[e], -B[e]
            g = gcd(m, n)
            m //= g
            n //= g

            def change(H, K, m=m, n=n):
                o = {x: m * H[x] + n * K[x] for x in H.keys() | K.keys()}
                return Counter({x: u for x, u in o.items() if u})

            H, B = change(H, K), change(B, D)
        else:
            g = gcd(*H.values())
            yield [(i, j, u // g) for (i, j), u in sorted(H.items())]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for e in (0, 1):
        R = list(form(e))
        assert len(R) == 81 - e
        print(len(R))
        X = basis(0)
        Y = basis(e)
        for r in R:
            s = Counter()
            assert all(abs(u) <= 6 for _, _, u in r)
            for i, j, u in r:
                for k, c in bracket(X[i], Y[j]).items():
                    s[k] += c * u
            assert not any(s.values())
            print(len(r), *(x for t in r for x in t))

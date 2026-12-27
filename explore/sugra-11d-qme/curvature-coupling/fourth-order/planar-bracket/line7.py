"""Degree fifteen in the effective projection on M2 pairs. Keep u7 symbolic."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, perm, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q

P = Path(__file__).resolve().parent


def operators():
    env = run_path(str(P / "quantum.py"))["omega"].__wrapped__.__globals__

    def truncate(op, M, N):
        op = op.__wrapped__

        @lru_cache(N)
        def apply(*args):
            return {
                (i, w): a
                for (i, w), a in op(*args).items()
                if i <= 1 and len(w) <= M and (0, 0) not in w
            }

        return apply

    for f, m, n in (
        ("pi", 3, 10000),
        ("nested", 2, 2000),
        ("pairs", 2, 2000),
        ("omega", 2, 10000),
    ):
        env[f] = truncate(env[f], m, n)
    h = env["heat"]
    env["Q"] = Q
    h["beta"].__wrapped__.__globals__["Q"] = Q

    def predict(r, d, h):
        if r > 3:
            return {}
        out = Counter()
        for i in range(min(1, (min(d, h) - 2 * r + 1) // 2) + 1):
            k = 2 * r - 1 + 2 * i
            for powers in splits(i, r):
                e = tuple(2 * m + 1 for m in powers)
                norm = Q(
                    factorial(d) * factorial(h), 4**i * prod(factorial(j) for j in e)
                )
                for x, y in product(splits(d - k, r), splits(h - k, r)):
                    w = tuple(sorted(zip(x, y)))
                    if (0, 0) in w:
                        continue
                    out[i, w] += (
                        norm * moment(x, y, e) / prod(factorial(idx) for idx in x + y)
                    )
        return out

    splits, moment = h["splits"], h["moment"]
    h["predict"] = predict
    return env


def ordered(n):
    env = run_path(str(P / "quantum.py"))["raw"].__wrapped__.__globals__
    env["Q"] = Q
    raw_back = env["raw"]
    raw0 = env["raw"].__wrapped__

    # Only the pure and singly raised words in the defining recurrence are large.
    def slim(x, y):
        return {
            (i, w): a
            for (i, w), a in raw0(x, y).items()
            if i <= 1 and len(w) <= 4 and (0, 0) not in w
        }

    high = lru_cache(12)(slim)
    low = lru_cache(3000)(slim)

    def raw(x, y):
        return high(x, y) if min(sum(x), sum(y)) >= 8 else low(x, y)

    env["raw"] = raw
    X, Y = (n, 0), (0, n)
    term = raw(X, Y)
    print("degree, ordered terms", n, len(term), flush=True)
    high.cache_clear()

    def truncate(op):
        op = op.__wrapped__

        @lru_cache(2000)
        def apply(*args):
            return {
                (i, w): a
                for (i, w), a in op(*args).items()
                if i <= 1 and len(w) <= 2 and (0, 0) not in w
            }

        return apply

    for f in ("raw", "bch", "comm3", "comm22"):
        env[f] = truncate(raw_back if f == "raw" else env[f])
    compact = env["raw"]
    env["raw"] = lambda x, y: term if (x, y) == (X, Y) else compact(x, y)
    return {
        k: v
        for k, v in env["unrestricted"](X, Y).items()
        if k[0] <= 1 and len(k[1]) <= 2
    }


def contraction(word, k):
    (p, q), (r, s) = word
    return sum(
        (-1) ** j
        * comb(k, j)
        * perm(p, k - j)
        * perm(q, j)
        * perm(r, j)
        * perm(s, k - j)
        for j in range(k + 1)
    )


def contractions():
    chamber = operators()
    values = {}
    for n in (13, 15):
        ans = chamber["omega"]((n, 0), (0, n))
        assert ans == ordered(n)
        print("chamber and ordered BCH, noncentral terms", n, len(ans))
        for i in range(2 if n == 15 else 1):
            k = n - 9 - 2 * i
            total = Q(0)
            for (j, w), c in sorted(ans.items()):
                if j != i or len(w) != 2:
                    continue
                wt = contraction(w, k)
                assert wt == contraction(w[::-1], k)
                if wt:
                    print("pair", n, i, k, w, c, wt)
                    total += c * wt
            val = F(int(total.numerator), int(total.denominator))
            values[n, i] = val / factorial(n) ** 2
            print("contraction, exponential", n, i, k, val, values[n, i])
    assert values[13, 0] * factorial(13) ** 2 == F(251772768, 7)
    assert values[15, 0] * factorial(15) ** 2 == F(2075949388800, 11)
    assert values[15, 1] * factorial(15) ** 2 == F(80727426360, 11)
    return values


def read(name, key):
    return [
        r.split()
        for r in (P / (name + ".log")).read_text().splitlines()
        if r.startswith(key)
    ]


def line(k, i):
    first, second = read("line_six", f"coefficient {k} {i} ")
    assert first == second
    x, y, z = map(F, first[-3:])
    assert (
        x == y * factorial(k) ** 2 and y * 24**i * (-1536) ** (int(first[3]) // 2) == z
    )
    return z


def at(k, n):
    return sum(F((-1) ** i, k ** (2 * i + 1) * (2 * i + 1)) for i in range(n))


def bounds(a, b):
    lo = 16 * at(5, 24) - 4 * at(239, 9)
    hi = 16 * at(5, 25) - 4 * at(239, 10)
    assert 3 < lo < hi < 4
    return tuple(sorted((a + b * lo * lo, a + b * hi * hi)))


def main():
    op = contractions()
    u01, u11 = map(F, read("quadratic_projection", "single marked pair shifts")[0][4:6])
    assert u01 == F(1, 3432) and u11 == F(2089, 399072960)
    a6, b6 = map(F, read("soft_distinct", "u6 ")[0][1:])
    Y6, Y7 = line(13, 0), line(15, 1)
    diag = F(factorial(12), factorial(16))
    earlier = F(factorial(10), 2 * factorial(16))
    assert diag == F(1, 43680) and 24 * 24024 * earlier == F(1, 20)
    D = 24 * 1536**2
    N6 = Y6 + 1536**2 * u01 * op[13, 0]
    N7 = Y7 + D * (u11 * op[15, 0] + u01 * op[15, 1])
    A7 = N7 - N6 / 20
    assert A7 == F(86662038521659, 537037779442735039218750)
    print("linear degree 13,15", Y6, Y7)
    print("duals", diag, earlier, D * diag)
    print("line plus first column, degree 13,15", N6, N7)
    print("reduced constant", A7)
    print("u7 if u12=0 rational pi2", a6 / 20 + A7, b6 / 20)
    lo, hi = bounds(a6 / 20 + A7, b6 / 20)
    assert 29536343951 < lo * 10**20 < hi * 10**20 < 29536343952
    print("strict u7 threshold times 10^20", 29536343951, 29536343952)
    b7 = F(read("reduced", "7 ")[0][-1])
    b7l = line(15, 4)
    print("d^4 V bulk line Wilson", b7, b7l, b7 - b7l)
    assert b7 - b7l == -F(2555923942591, 99602576238911996250)
    h2 = F(read("marked_interval", "converted ")[0][-1])
    sp = F(read("marked_interval_sp", "full ")[0][-1])
    for name, v in (("line plus h=2", Y7 + h2), ("line plus h=2 and SP", Y7 + h2 + sp)):
        print(name, v)
        assert v < lo
        print("u7-free gap rational pi2", a6 / 20 + A7 - v, b6 / 20)
        n = 10**20 * (lo - v) // 1
        assert n < 10**20 * (lo - v) < 10**20 * (hi - v) < n + 1
        print("strict gap times 10^20", n, n + 1)
    q, j, k = map(F, read("projections", "soft 7 ")[0][2:])
    assert (j, k) == (210, -6)
    print("soft combination constant, u6, pair", q - j * A7, -k - j / 20, j * D * diag)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()

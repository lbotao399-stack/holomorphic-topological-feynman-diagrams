"""Four-loop conversion at [sigma2 eta^4] from the h=2 folded graphs."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import factorial, lcm, prod
from pathlib import Path
from runpy import run_path

P = Path(__file__).resolve().parent
ep = run_path(str(P / "endpoint.py"))
env = run_path(str(P / "quantum.py"))["raw"].__wrapped__.__globals__
raw0 = env["raw"].__wrapped__


@cache
def raw(x, y):
    return {k: v for k, v in raw0(x, y).items() if k[0] <= 1 and len(k[1]) <= 3}


env["raw"] = raw
swaps = env["swaps"]
convert, det = ep["convert"], ep["det"]
sp = ep["sp"]
a, b, c, u, v = [ep[k] for k in "abcuv"]
B0 = Q(323, 1037836800)
B1 = Q(6200209, 45831035250 * 1536 * 24)
D = 24 * 1536**2


@cache
def linear(w, j, i):
    m = len(w)
    if m == 1:
        return int(j == i == 0 and w[0] == (0, 0))
    if (0, 0) in w:
        return 0
    d = m - 1 + 3 * j + 2 * i
    assert tuple(map(sum, zip(*w))) == (d, d)
    if any(sum(k) > d for k in w):
        return 0
    ans = Q()
    for (order, h), weight in swaps(m):
        a, b = order[h - 1 : h + 1]
        if w[a] == w[b]:
            continue
        for (n, t), val in raw(w[a], w[b]).items():
            if n > i or len(t) > j + 1:
                continue
            out = (
                tuple(w[k] for k in order[: h - 1])
                + t
                + tuple(w[k] for k in order[h + 1 :])
            )
            ans += weight * val * linear(out, j - len(t) + 1, i - n)
    ans /= factorial(m)
    if i == 0:
        assert ans == env["linear"](w, m - 1 + j)
    return ans


def check_word(w, j, i):
    for r in range(len(w) - 1):
        rev = w[:r] + (w[r + 1], w[r]) + w[r + 2 :]
        diff = linear(w, j, i) - linear(rev, j, i)
        assert diff == sum(
            val * linear(w[:r] + t + w[r + 2 :], j + 1 - len(t), i - n)
            for (n, t), val in raw(w[r], w[r + 1]).items()
            if n <= i and len(t) <= j + 1
        )
    assert linear(w[::-1], j, i) == (-1) ** (len(w) - 1 + j) * linear(w, j, i)


@cache
def projection(L, j, i):
    d = L - 1 + 3 * j + 2 * i
    if L == 2:
        word = ((d, 0), (0, d))
        check_word(word, j, i)
        return {(d,): Q(linear(word, j, i), factorial(d) ** 2)}
    out = {}
    for ell in range(d + 1):
        for k in range(d - ell + 1):
            n = d - k - ell
            word = ((ell + n, 0), (0, ell + k), (k, n))
            check_word(word, j, i)
            val = Q(
                (-1) ** (k + n) * linear(word, j, i),
                prod(factorial(x) for y in word for x in y),
            )
            if val:
                out[ell, k, n] = val
    for (ell, k, n), entry in out.items():
        assert entry == out.get((k, ell, n), 0)
        if not j % 2:
            assert entry + out.get((k, n, ell), 0) + out.get((n, ell, k), 0) == 0
    return out


def evaluate(probes, j, i):
    L = len(probes)
    if L == 2:
        factors = [convert(det(*probes))]
    else:
        x, y, z = probes
        factors = [convert(det(p, q)) for p, q in ((x, y), (y, z), (z, x))]
    terms = projection(L, j, i)
    den = lcm(*(p.denominator for p in terms.values()))
    return sum(
        int(c * den) * prod(x**n for x, n in zip(factors, d)) for d, c in terms.items()
    ), den


def calc(shape, perm):
    triple = sum(shape) == 5
    ori, F, probes = ep["integrand"](triple, shape, perm)
    probes = probes[::-1]
    if triple:
        pref = convert(-u * v)
        m = perm.index(1)
    else:
        pref = convert(sp.cancel(ori / (a * b * c**2 * (a + b + c))))
        m = -1
    F = [convert(f) for f in F]
    fac = prod(F) * pref
    data = {(j, i): evaluate(probes, j, i) for j in (0, 2) for i in range(2)}

    def W(j, i, poly):
        w, den = data[j, i]
        return ep["integ"](fac * poly * w, shape, m) / den

    S2, S6, S8 = [sum(f**e for f in F) for e in (2, 6, 8)]
    assert [W(0, 0, 1), W(0, 0, S2) / 24 + W(0, 1, 1)] == ep["calc"](shape, perm, 1)
    degree13 = (B0 * W(0, 0, S6), W(2, 0, 1))
    degree15 = (
        B1 * W(0, 0, S8),
        B0 * W(0, 0, S2 * S6 - S8) / 24,
        B0 * W(0, 1, S6),
        W(2, 0, S2) / 24,
        W(2, 1, 1),
    )
    return degree13, degree15


def main():
    for L in (2, 3):
        for j in (0, 2):
            for i in range(2):
                t = projection(L, j, i)
                print(
                    "W",
                    L,
                    j,
                    i,
                    "terms",
                    len(t),
                    "den",
                    lcm(*(p.denominator for p in t.values())),
                    "value",
                    next(iter(t.values())) if L == 2 else "-",
                )
    old = [Q(), Q()]
    new = [Q() for _ in range(5)]
    for shape in ((1, 3, 2), (2, 2, 2), (2, 2, 1)):
        sign = -1 if sum(shape) == 5 else 1
        for perm in permutations(range(3 if sign < 0 else 2)):
            if shape == (2, 2, 2) and perm == (1, 0):
                continue
            k13, k15 = calc(shape, perm)
            print(
                "shape",
                shape,
                "order",
                perm,
                "sign",
                sign,
                "old",
                *k13,
                "new",
                *k15,
                flush=True,
            )
            old = [a + sign * b for a, b in zip(old, k13)]
            new = [a + sign * b for a, b in zip(new, k15)]
    print("old", *old, sum(old))
    assert old == [
        Q(7531195873, 18884778171950186496000000),
        -Q(17640092731, 223943095000591110144000000),
    ]
    print("new", *new, sum(new))
    print("converted", *(D * x for x in new), D * sum(new))
    print("post-h2 threshold", D * sum(new) + Q(3246181927, 25191752483475703125))
    assert D * sum(new) == Q(2918579892751891295903, 23313541182545839336241833828125)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()

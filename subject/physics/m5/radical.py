"""Wick and Leibniz checks for the spin-four M5 singular field.

The finite sheets use x=N, y=-(N+3), 2 lambda_0 = 1. The all-rank test
keeps kappa, d and N symbolic. Python 3 and SymPy. Enable assertions.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial

import sympy as s


def add(*terms):
    result = defaultdict(int)
    for term in terms:
        for word, coeff in term.items():
            result[word] += coeff
    return {k: v for k, v in result.items() if v}


def mul(a, b):
    result = defaultdict(int)
    for u, c in a.items():
        for v, h in b.items():
            result[tuple(sorted(u + v))] += c * h
    return {k: v for k, v in result.items() if v}


def scale(value, a):
    return {k: value * v for k, v in a.items()} if value else {}


def D(poly, n=1):
    for _ in range(n):
        out = defaultdict(int)
        for word, c in poly.items():
            for i, (j, r) in enumerate(word):
                out[tuple(sorted(word[:i] + ((j, r + 1),) + word[i + 1 :]))] += c
        poly = {k: v for k, v in out.items() if v}
    return poly


def choose(a, h):
    value = F(1)
    for j in range(h):
        value *= F(a - j, j + 1)
    return value


def miura(currents, d):
    result = [{(): 1}] + [{} for j in range(4)]
    for x in reversed(currents):
        result = [result[0]] + [
            add(result[k], mul(x, result[k - 1]), scale(d, D(result[k - 1])))
            for k in range(1, 5)
        ]
    assert not result[1]
    return result[2:]


def residue(currents, a, C):
    result = [{(): 1}] + [{} for j in range(4)]
    for x in reversed(currents):
        bell = [{(): 1}]
        for _ in range(4):
            bell.append(add(D(bell[-1]), mul(scale(C, x), bell[-1])))
        out = []
        for n in range(5):
            out.append(
                add(
                    *(
                        scale(
                            choose(a, i) * choose(a - i, k),
                            mul(bell[i], D(result[n - i - k], k)),
                        )
                        for i in range(n + 1)
                        for k in range(n + 1 - i)
                    )
                )
            )
        result = out
    return result[-1]


def wick(A, B, level, N, minimum):
    @lru_cache(maxsize=1024)
    def terms(left, right):
        if not left:
            return ((0, (), right, 1),)
        i, r = left[0]
        data = defaultdict(int)
        for p, u, v, h in terms(left[1:], right):
            data[p, (left[0],) + u, v] += h
        for k, (j, t) in enumerate(right):
            coeff = level // N * (N * (i == j) - 1) * (-1) ** r * factorial(1 + r + t)
            for p, u, v, h in terms(left[1:], right[:k] + right[k + 1 :]):
                data[p + 2 + r + t, u, v] += coeff * h
        return tuple((*key, h) for key, h in data.items() if h)

    out = defaultdict(lambda: defaultdict(int))
    for left, a in A.items():
        for right, b in B.items():
            for pole, u, v, h in terms(left, right):
                if pole < minimum:
                    continue
                deriv = {u: 1}
                for shift in range(pole - minimum + 1):
                    if not deriv:
                        break
                    for w, coeff in deriv.items():
                        out[pole - shift][tuple(sorted(w + v))] += F(
                            a * b * h * coeff, factorial(shift)
                        )
                    deriv = D(deriv)
    terms.cache_clear()
    return {
        p: {u: v for u, v in rows.items() if v}
        for p, rows in out.items()
        if any(rows.values())
    }


def finite(N):
    level = N * (N + 3)
    d = 3
    a = F(3, N)
    C = F(1, N)
    currents = [{((i, 0),): 1} for i in range(N - 1)]
    currents.append(scale(-1, add(*currents)))
    U2, U3, U4 = miura(currents, d)
    T = scale(F(-1, level), U2)
    W = add(U3, scale(F(-(N - 2) * d, 2), D(U2)))
    tt = wick(T, T, level, N, 0)
    central = F(-2 * (N - 1) * (4 * N + 3), N + 3)
    assert tt[4] == {(): central / 2}
    lam = add(tt[0], scale(F(-3, 10), D(T, 2)))
    S = add(
        U4,
        scale(F(-(N - 3) * d, 2), D(U3)),
        scale(F(d**2 * (N - 3) ** 2, 12), D(U2, 2)),
        scale(F(-(N - 3) * level**2, 2 * N), tt[0]),
    )
    assert residue(currents, a, C) == scale(a * C**4, S)
    if N == 3:
        assert not S
    else:
        assert S and tt[0] != mul(T, T)
        assert wick(T, S, level, N, 1) == {1: D(S), 2: scale(4, S)}
        assert not wick(S, S, level, N, 8)
    if N == 2:
        assert S == scale(F(level**2, 4), lam)
    assert not wick(W, S, level, N, 4)
    strength = level**3 * (22 + 5 * central) / 16 / N
    second = add(
        scale(F(3, 10) * strength, D(T, 2)),
        scale(F(2 * level**3, N), lam),
        scale(-4 * level, S),
    )
    first = add(
        scale(strength / 15, D(T, 3)),
        scale(F(level**3, N), D(lam)),
        scale(-2 * level, D(S)),
    )
    expected = {
        6: scale(strength * central / 3, {(): 1}),
        4: scale(2 * strength, T),
        3: scale(strength, D(T)),
        2: second,
        1: first,
    }
    assert wick(W, W, level, N, 1) == {j: p for j, p in expected.items() if p}
    print(
        "sheets",
        N,
        "central",
        central,
        "W terms",
        len(W),
        "spin four terms",
        len(S),
        "all poles pass",
    )


def symbolic():
    n, d, k = s.symbols("N d kappa")
    j0 = [1, 1, -2]
    z = -(n - 3) / (2 * n)

    def B(x):
        return x * (x - 1) / 2

    e = 3

    def W(i, r):
        if r == 0:
            return j0[i] ** 2
        if r == 1:
            return -d * ((i + 1 - n / 2) * j0[i] + sum(j0[:i]))
        if r == 2:
            return -(d**2) * i * (n - 1 - i) / 2

    def S(i, r):
        if r == 0:
            return (1 + 2 * z) * e * j0[i] - j0[i] ** 3
        if r == 1:
            return d * (
                sum(
                    (i - (j < i) - (h < i) - (n - 3) / 2) * j0[j] * j0[h]
                    for j, h in combinations(range(3), 2)
                    if i not in (j, h)
                )
                - 2 * z * i * e
            )
        if r == 2:

            def w(h):
                m = i - (h < i)
                return B(m) - (n - 3) * m / 2 + (n - 3) ** 2 / 12

            return (
                d**2 * sum(w(h) * j0[h] for h in range(3) if h != i) + z * k * j0[i] / 2
            )

    def a(r):
        tail = (
            -(d**2) * n * (n - 1) * (n - 2) / 12
            if r == 2
            else sum(W(i, r) for i in range(3))
        )
        return s.factor(
            6
            * k
            * (-1) ** r
            * sum((W(i, r) - tail / n) * S(i, 2 - r) for i in range(3))
            / (-2)
        )

    for r in range(3):
        print("single", r, a(r))
    b = 3 * k**2 * ((1 + 2 * z) - 3 * (1 - 2 / n))
    print("double", s.factor(b))
    eq = s.factor(sum(a(r) for r in range(3)) + b)
    assert s.cancel(eq - 3 * k * (n - 3) * (n * (n + 3) * d**2 - 9 * k) / (2 * n)) == 0
    assert s.cancel(eq.subs(d**2, 9 * k / (n * (n + 3)))) == 0
    print("fourth pole / cubic", eq)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    symbolic()
    for N in (2, 3, 4, 5, 6):
        finite(N)

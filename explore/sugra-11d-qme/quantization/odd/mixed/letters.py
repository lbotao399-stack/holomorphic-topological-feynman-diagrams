"""Hamiltonian action and compensated brackets on the mixed frame."""

import sys
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial


def w(a):
    g, p, q = a
    if g == "V":
        return 4 * p - 5, 2 * p - 3, -2 - p, 0, p
    if g == "T":
        return 6 * p + 2 * q - 5, 4 * p + 2 * q - 3, p + 2 * q + 2, -1, p
    if g == "H":
        return 4 * p + 6 * q - 7, 2 * p + 4 * q - 3, q + 1 - p, 0, p + q - 1
    if g == "B":
        return 2 * (p + q) - 6, 2 * (p + q) - 4, 2 * (p - q) - 1, q, 0
    if g == "G":
        return -6, -2, 0, 1, 0


def table(cap=28):
    vs = [("V", 0, 0), ("T", 0, 0)]
    ps = [("B", 0, 1), ("B", 2, 0), ("B", 1, 1), ("B", 0, 2), ("G", 0, 0)]
    pool = [("V", p, 0) for p in range(1, cap)]
    pool += [("T", j, l) for j, l in product(range(cap), repeat=2) if j + l]
    pool += [("H", p, q) for p, q in product(range(cap), repeat=2) if p + 2 * q >= 2]
    vs += sorted((v for v in pool if max(w(v)[:2]) <= cap), key=lambda v: (w(v), v))
    ps += [("B", n - j, j) for n in range(3, (cap + 4) // 2 + 1) for j in range(n + 1)]
    return vs, ps


if not __debug__:
    raise RuntimeError("Enable assertions")
P = 251
N = int(sys.argv[1])
assert N in (0, 5)
vs, ps = table(21)
n = len(vs)
A = vs + ps
index = {v: i for i, v in enumerate(A)}
GAM = n + 4
B = [(i, u, v) for i, (z, u, v) in enumerate(A) if z == "B"]
H0 = [(i, u) for i, u, v in B if not v]


def inv(x):
    return pow(x, -1, P)


def term(s, k, u):
    if u:
        s[k] = (s.get(k, 0) + u) % P
        if not s[k]:
            del s[k]


cost = [max(w(i)[1], 0) for i in A]


@lru_cache(maxsize=80000)
def mul(a, b, limit=N + 1):
    if len(a) + len(b) > limit:
        return None
    c = tuple(sorted(a + b))
    if len(c) > 1 and sum(cost[i] for i in c) > 21:
        return None
    return c


def plus(a, i):
    return mul(a, (i,))


def var(p, q, t):
    # G = t z^p R^q
    g = {(p, q, ()): t}
    return g


def initial(v):
    z, p, q = v
    if z == "H":
        return var(p, q + 1, inv(q + 1)), {}
    if z == "V":
        return var(p + 2, 0, -inv(p + 2)), {}
    return {}, {
        (p, p + q + 1, ()): -factorial(p) * factorial(q) * inv(factorial(p + q + 1)) % P
    }


def binary_terms(d, budget, lo=0):
    if not d:
        yield ()
        return
    for i in range(lo, len(B)):
        b = B[i]
        k = budget - b[1] - b[2]
        if k < d - 1:
            break
        for r in binary_terms(d - 1, k, i):
            yield (b,) + r


# Scalars are stored by sorted tuples of input labels. Each W_j and
# each coefficient of the potential variation has keys (y,t,scalars).
def data(v):
    # The z coefficients of the scalar expression and W.
    g, w0 = initial(v)
    Z0 = defaultdict(dict)
    for (p, q, _), c in g.items():
        for d in range(min(q, N + 1) + 1):
            for ii in binary_terms(d, 14 - q + d):
                j = p + q - d
                if not j:
                    continue
                m = q - d + sum(u for _, u, _ in ii)
                k = sum(v for _, _, v in ii)
                mon = tuple(i for i, _, _ in ii)
                if m + k > 14 or sum(cost[i] for i in mon) > 21:
                    continue
                t = c * j * factorial(q) // factorial(q - d)
                for i in set(mon):
                    t //= factorial(mon.count(i))
                term(Z0[j - 1], (m, k, mon), t)
    W = defaultdict(dict)
    for (j, m, mon), c in w0.items():
        term(W[j], (m, 0, mon), c)
    Wt = {}
    for j in range(max([*Z0, *W, 0]), -1, -1):
        for (m, k, mon), c in W[j].items():
            if len(mon) > N:
                continue
            if j:
                z = plus(mon, GAM)
                if z is not None:
                    term(Z0[j - 1], (m, k, z), j * c)
            for i, x, y in B:
                if m + k + x + y - 2 > 14:
                    break
                f = x * k - y * m
                if f and m + k + x + y - 2 <= 14:
                    z = plus(mon, i)
                    if z is not None:
                        term(Z0[j], (m + x - 1, k + y - 1, z), c * f)
        if j:
            for (m, k, mon), c in Z0[j].items():
                if k + m < 15:
                    term(W[j - 1], (m, k + 1, mon), -c * inv(k + 1))
                if not k and len(mon) <= N:
                    term(Wt, (j - 1, m, mon), -c)
    K = {}
    for (m, k, mon), c in Z0[0].items():
        if not k and m < 2:
            if len(mon) <= N:
                term(g, (1 - m, m, mon), -c)
        elif ("B", m, k) in index:
            j = index["B", m, k]
            term(K, (j, mon), c)
    return g, w0, Wt, K


# At t=0 the integration constants of W do not vary. Include both
# plane derivatives of W before dividing out z^p Z(y,0)^q.
def bracket(a, b):
    gi, si, ti, _ = a
    gj, sj, tj, _ = b
    g = {}
    ws = defaultdict(dict)
    for (p, q, x), c in gi.items():
        for (r, l, y), e in gj.items():
            if not (q * r - p * l):
                continue
            z = mul(x, y, N)
            if z is not None:
                term(g, (p + r - 1, q + l - 1, z), c * e * (q * r - p * l))
    for s, t, sgn in [(sj, ti, 1), (si, tj, -1)]:
        for (j, p, x), c in s.items():
            for (k, q, y), e in t.items():
                term(ws[j + k], (p + q - 1, y), sgn * p * c * e)
    co = {}
    for gg, s, sgn in [(gi, sj, 1), (gj, si, -1)]:
        for (p, r, x), c in gg.items():
            if not r:
                continue
            for (k, q, _), e in s.items():
                if not k:
                    continue

                for d in range(min(r - 1, N - len(x)) + 1):
                    for ii in combinations_with_replacement(H0, d):
                        z = mul(x, tuple(i for i, _ in ii), N)
                        if z is None:
                            continue
                        t = sgn * k * c * e * factorial(r) // factorial(r - 1 - d)
                        for i in set(ii):
                            t //= factorial(ii.count(i))
                        term(
                            ws[p + r + k - 2 - d],
                            (q + r - 1 - d + sum(u for _, u in ii), z),
                            t,
                        )
    for j in range(max(ws, default=-1), -1, -1):
        for (m, x), c in ws[j].items():
            if m > j:
                l = m - j - 1
                if ("T", j, l) in index:
                    term(
                        co,
                        (index["T", j, l], x),
                        -c * factorial(m) * inv(factorial(j) * factorial(l)),
                    )
            elif len(x) < N:
                term(g, (j - m, m, plus(x, GAM)), c)

                for d in range(1, min(m, N - len(x)) + 1):
                    for ii in combinations_with_replacement(H0, d):
                        z = mul(x, tuple(i for i, _ in ii), N)
                        if z is None:
                            continue
                        t = -c * factorial(m) // factorial(m - d)
                        for i in set(ii):
                            t //= factorial(ii.count(i))
                        term(ws[j - d], (m - d + sum(u for _, u in ii), z), t)
    for (p, r, x), c in g.items():
        v = ("H", p, r - 1) if r else ("V", p - 2, 0)
        if v in index:
            term(co, (index[v], x), c * (r or -p))
    return co


def main():
    print(n, len(ps))
    for x in A:
        print(*w(x), *x)
    d = []
    for v in vs:
        d.append(data(v))

    def output(i, j, k, c, x):
        assert c % P
        assert (
            sum(w(A[h])[0] for h in (i,) + x + ((j,) if j >= 0 else ())) + 3
            == w(A[k])[0]
        ), (A[i], A[j], A[k], x, c)
        assert (
            sum(w(A[h])[1] for h in (i,) + x + ((j,) if j >= 0 else ())) + 1
            == w(A[k])[1]
        )
        assert (
            sum(w(A[h])[2] for h in (i,) + x + ((j,) if j >= 0 else ())) == w(A[k])[2]
        )
        print(i, j, k, c % P, len(x), *x)

    for i, (*_, K) in enumerate(d):
        for (k, x), c in K.items():
            output(i, -1, k, c, x)
    for i, j in combinations(range(n), 2):
        for (k, x), c in bracket(d[i], d[j]).items():
            output(i, j, k, c, x)


if __name__ == "__main__":
    main()

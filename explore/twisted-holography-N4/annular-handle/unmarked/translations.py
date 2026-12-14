"""Independent signed central and two-by-two matrix tests for translations.md."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb
from random import Random
import json
from flint import fmpz_mat as Mat

R = range(3)
I = tuple((i, j, k, (j - i) * (k - i) * (k - j) // 2) for i, j, k in permutations(R))


@cache
def wedge(m, n):
    if m & n:
        return 0
    sign = 1
    while m:
        bit = m & -m
        if (n & (bit - 1)).bit_count() & 1:
            sign = -sign
        m -= bit
    return sign


def nz(a):
    return {k: v for k, v in a.items() if v}


def inc(a, b, v=1):
    for k, u in b.items():
        a[k] += u * v


# Central polynomial. Keys are the three x powers, the z power
# and the exterior mask of xi.
def change(a, j, d):
    return a[:j] + (a[j] + d,) + a[j + 1 :]


def deriv(u, i, odd=False):
    v = Counter()
    for a, w in u.items():
        if odd:
            if a[4] >> i & 1:
                b = change(a, 4, -(1 << i))
                v[b] += w * wedge(1 << i, b[4])
        elif a[i]:
            v[change(a, i, -1)] += w * a[i]
    return nz(v)


def mult(u, v):
    x = Counter()
    for a, b in u.items():
        for c, d in v.items():
            sign = wedge(a[4], c[4])
            if sign:
                x[tuple(i + j for i, j in zip(a, c))] += sign * b * d
    return nz(x)


def translate(u, i):
    # R_i/tau on x,xi,z, retaining z in the second variation.
    out = Counter()
    for j, k, l, s in I:
        if j == i:
            inc(out, mult({(0, 0, 0, 0, 1 << l): s}, deriv(u, k)))
    inc(out, mult({(0, 0, 0, 1, 0): -1}, deriv(u, i, True)))
    return nz(out)


def biv(h):
    v = Counter()
    for i, j, k, s in I:
        if i < j:
            inc(v, mult({(0, 0, 0, 0, (1 << i) + (1 << j)): s}, deriv(h, k)))
    return nz(v)


def check(u, p):
    d = Counter()
    for i in R:
        inc(d, deriv(deriv(u, i, True), i))
    assert not nz(d)
    assert all(sum(a[:4]) + a[4].bit_count() == p for a in u)
    assert all(a[3] == 0 or (a[3] == 1 and not a[4]) for a in u)
    h = {change(a, 3, -1): -w for a, w in u.items() if a[3]}
    assert biv(h) == {a: w for a, w in u.items() if a[4].bit_count() == 2}


def bracket(f, g):
    parity = next(iter(f))[4].bit_count() % 2
    u = Counter()
    for i in R:
        inc(u, mult(deriv(f, i, True), deriv(g, i)), 1 if parity else -1)
        inc(u, mult(deriv(f, i), deriv(g, i, True)), -1)
    return nz(u)


def independent(cols):
    keys = sorted(set().union(*cols))
    mat = Mat([[u.get(k, 0) for u in cols] for k in keys])
    rref, den, n = mat.rref()
    idx = [next(j for j in range(len(cols)) if rref[i, j]) for i in range(n)]
    return [cols[i] for i in idx]


def generating(p):
    a, b, c = [], [], []
    for x in range(p + 1):
        for y in range(p - x + 1):
            u = {(x, y, p - x - y, 0, 0): 1}
            a.append(u)
            t = [translate(u, i) for i in R]
            b.extend(t)
            for i, j, k, s in I:
                if i > j:
                    continue
                q = translate(t[j], i)
                neg = translate(t[i], j)
                assert q == {r: -v for r, v in neg.items()}
                h = {r: s * v for r, v in deriv(u, k).items()}
                exp = Counter(biv(h))
                inc(exp, mult({(0, 0, 0, 1, 0): -1}, h))
                assert q == nz(exp)
                c.append(q)
    out = list(map(independent, (a, b, c)))
    assert [len(x) for x in out] == [comb(p + 2, 2), p * (p + 2), comb(p + 1, 2)]
    for z in out:
        for t in z:
            check(t, p)
    return out


def centre():
    dims = {}
    basis = []
    for p in range(2, 10):
        t = generating(p)
        dims[p] = [len(x) for x in t]
        if p <= 5:
            basis.extend((p, r, v) for r, z in enumerate(t) for v in z)
    count = Counter()
    for (p, i, f), (q, j, g) in product(basis, repeat=2):
        z = bracket(f, g)
        check(z, p + q - 2)
        assert all(k[4].bit_count() + 2 * k[3] == i + j - 1 for k in z)
        assert not z or (i, j) not in ((0, 0), (2, 2))
        if z:
            count[str(i) + str(j)] += 1
    return dict(dimensions=dims, brackets=len(basis) ** 2, nonzero=count)


# Two noncommuting colors. Matrix entries are exterior polynomials in
# rho, sigma and three fermion parameters, in that order. The products
# below use no simplified wedge identities apart from the odd signs.
zero = Mat(2, 2)
one = Mat([[1, 0], [0, 1]])


def put(t, k, u):
    v = t.get(k, zero) + u
    if v != zero:
        t[k] = v
    elif k in t:
        del t[k]


def multiply(A, B):
    t = {}
    for i, a in A.items():
        for j, b in B.items():
            sg = wedge(i, j)
            if sg:
                put(t, i | j, sg * (a * b))
    return t


def plus(A, B, c=1):
    s = A.copy()
    for k, v in B.items():
        put(s, k, c * v)
    return s


def prodm(seq):
    m = {0: one}
    for a in seq:
        m = multiply(m, a)
    return m


def tr(A):
    return {i: int(a[0, 0] + a[1, 1]) for i, a in A.items() if a[0, 0] + a[1, 1]}


def det(a, b, c):
    return sum(s * a[i] * b[j] * c[k] for i, j, k, s in I)


def matrices():
    rng = Random(13)

    def mat():
        return Mat(2, 2, [rng.randrange(-3, 4) for _ in range(4)])

    X = [mat() for _ in R]
    beta = [{1 << (6 + i): mat()} for i in R]
    top = {0: mat()}
    rho = [{1 << i: one} for i in R]
    sigma = [{8 << i: one} for i in R]
    diff = [plus(x, y, -1) for x, y in zip(rho, sigma)]

    def lin(A, t):
        f = {}
        for a, b in zip(A, t):
            f = plus(f, b, a)
        return f

    def field(a, t):
        v = {0: sum((x * y for x, y in zip(a, X)), zero)}
        for i, j, k, s in I:
            v = plus(v, multiply(t[i], beta[k]), a[j] * s)
            if j < k:
                v = plus(v, prodm([t[j], t[k], top]), a[i] * s)
        return v

    tests = exchanges = nonzero = quartic = 0
    for a, b, c in [
        ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
        ((1, 2, 0), (0, 1, 1), (0, 0, 1)),
        ((1, 0, 1), (2, 1, 0), (1, 1, 0)),
    ]:
        assert det(a, b, c) == 1
        omega = lin(
            [det(x, b, a) * (-1) for x in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]], diff
        )
        F, G = field(a, rho), field(b, sigma)
        for shift in [c, tuple(x + y + z for x, y, z in zip(c, a, b))]:
            rel = lin(
                [det(a, x, shift) for x in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]], diff
            )
            t = [plus(x, rel, v) for x, v in zip(sigma, b)]
            A = field(a, t)
            B = field(b, t)
            assert multiply(omega, F) == multiply(omega, A)
            assert multiply(omega, G) == multiply(omega, B)
            # Both slots after common translation, comparing ordered traces
            # and every swap primitive without dividing by the factorials.
            for p, q in product(range(2, 5), repeat=2):
                raw = tr(prodm([omega] + [F] * (p - 1) + [G] * (q - 1)))
                assert raw == tr(prodm([omega] + [A] * (p - 1) + [B] * (q - 1)))
                S = Counter()
                for pos in combinations(range(p + q - 2), p - 1):
                    x = [A if k in pos else B for k in range(p + q - 2)]
                    w = [int(k not in pos) for k in range(p + q - 2)]
                    value = tr(prodm([omega] + x))
                    inc(S, value)
                    nonzero += int(value != raw)
                    while any(u > v for u, v in zip(w, w[1:])):
                        j = next(j for j, (u, v) in enumerate(zip(w, w[1:])) if u > v)
                        correction = plus(multiply(A, B), multiply(B, A), -1)
                        y = tr(prodm([omega] + x[:j] + [correction] + x[j + 2 :]))
                        t0 = Counter(value)
                        inc(t0, y)
                        value = nz(t0)
                        w[j], w[j + 1] = 0, 1
                        x[j], x[j + 1] = A, B
                        exchanges += 1
                    assert value == raw
                quartic += int(any((k & 63).bit_count() == 4 for k in raw))
                assert all((k & 63).bit_count() <= 3 for k in nz(S))
                tests += 1
    assert quartic and nonzero
    return dict(
        matrix_tests=tests,
        shuffles_changing_trace=nonzero,
        raw_quartic=quartic,
        adjacent_exchanges=exchanges,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(central=centre(), translations=matrices()), indent=2, sort_keys=True
        )
    )

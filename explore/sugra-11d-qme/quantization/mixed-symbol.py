"""Cubic Jacobian jets by inverse moments and radial volume reduction."""

from functools import cache, lru_cache
from itertools import product
from math import comb, factorial, prod

P = 1009


def inv(t):
    return pow(t, -1, P)


beta = -24 * inv(5) % P


def mass(v):
    return 3 * v[0] + v[1] - 1


def weight(vs):
    return sum(map(mass, vs))


def letters(w):
    return [(j, w + 1 - 3 * j) for j in range((w + 1) // 3 + 1)]


def basis(w):
    return [(i, (w - 2 * i) // 3) for i in range(w // 2 + 1) if (w - 2 * i) % 3 == 0]


@cache
def ifact(n):
    return inv(factorial(n))


@lru_cache(150000)
def moment(j, r, vs):
    # Recover the mixed moment along the X flow, including negative shifts.
    w = weight(vs)
    d = 3 * j + r - 3
    if r < 2 or 2 * j + r < 2 or d > w:
        return 0
    if r == 2:
        if not vs and not j:
            return beta
        if len(vs) == 1 and vs[0][0] == j:
            return ifact(vs[0][1])
        return 0
    x = (w - d + 1) * moment(j, r - 1, vs) - 24 * (r - 1) * moment(j + 1, r - 2, vs)
    for i, (k, l) in enumerate(vs):
        x += (
            (r - 1)
            * (2 * k + 5)
            * ifact(l)
            * moment(j + 1 - k, r - 2, vs[:i] + vs[i + 1 :])
        )
    return x * inv(2 * j + 2 * r + 1) % P


@cache
def splits(vs):
    return tuple(
        (
            tuple(v for i, v in enumerate(vs) if (mask >> i) & 1),
            tuple(v for i, v in enumerate(vs) if not (mask >> i) & 1),
        )
        for mask in range(1, (1 << len(vs)) - 1)
    )


@cache
def factor(j, r):
    return (
        (2 * j + 1)
        * inv(3)
        * prod(2 * j + 3 + 2 * i for i in range(r))
        * pow(2, -r, P)
        * ifact(r)
        % P
    )


@lru_cache(20000)
def psi(j, vs):
    if not vs and j == 1:
        return 1
    r = weight(vs) + 3 - 3 * j
    if r < 2 or 2 * j + r < 2:
        return 0
    return factor(j, r) * moment(j, r, vs) % P


def fcoeff(n, vs):
    # Coefficient of s^n in the mixed derivative of (Q^(1/2) Q_R)^2.
    x = 0
    for left, right in (((), vs), (vs, ()), *splits(vs)):
        a = max(1, (weight(left) + 1) // 3)
        b = max(1, (weight(right) + 1) // 3)
        x += sum(psi(j, left) * psi(n + 1 - j, right) for j in range(n + 1 - b, a + 1))
    return x % P


Z = 65536
R = 256
Y = 1
q = {R: 1, Z + Y: -1, 3 * Y: -1}
qy = {Z: -1, 2 * Y: -3}


@cache
def xpow(j):
    return {Z * k + R * (j - k) + k: (-1) ** k * comb(j, k) % P for k in range(j + 1)}


def plus(a, b, k=1, shift=0):
    for i, x in b.items():
        j = i + shift if shift else i
        v = (a.get(j, 0) + k * x) % P
        if v:
            a[j] = v
        else:
            a.pop(j, None)
    return a


def times(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, 0) + x * y
    return {i: x % P for i, x in out.items() if x % P}


def diff(a, d):
    return {i - d: ((i // d) % 256) * x % P for i, x in a.items() if (i // d) % 256}


def divide(f):
    # Solve for the next U,V,Y by descending powers of y.
    b = [{} for i in range(max((i % 256 for i in f), default=1) + 2)]
    for i, x in f.items():
        b[i % 256][i - i % 256] = x
    t = {}
    for l in reversed(range(2, len(b))):
        if not b[l]:
            continue
        n = l - 2
        v = -inv(2 * n + 3)
        plus(t, b[l], v, n * Y)
        plus(b[l - 2], b[l], (2 * n + 1) * v, Z)
        if n:
            plus(b[l - 3], b[l], -2 * n * v, R)
    return plus({}, b[1], -1), b[0], t


def radial(vs):
    w = weight(vs)
    f = {}
    for n in range((w + 3) // 3 + 1):
        plus(f, xpow(n), fcoeff(n, vs), w + 3 - 3 * n)
    return f


@lru_cache(600)
def solve(vs):
    # Subtract products involving only proper subsets of the labelled slots.
    f = radial(vs)
    g = {}
    k = {}
    for a, b in splits(vs):
        ua, _, ta, da, ga, _ = solve(a)
        _, _, tb, db, _, kb = solve(b)
        plus(g, times(ua, tb), -1)
        plus(g, times(ta, tb), -3, Y)
        for c, d in splits(b):
            plus(g, times(ta, times(solve(c)[2], solve(d)[2])), -1)
        plus(k, times(da, db))
        plus(f, times(ga, kb), -1)
    plus(f, g, -1)
    plus(f, times(q, k), -1)
    u, v, t = divide(f)
    d = diff(t, Y)
    plus(g, v)
    plus(g, u, -1, Y)
    plus(g, times(qy, t))
    plus(k, d, 2)
    return u, v, t, d, g, k


def density(vs):
    # Push planar area through the transformation using Taylor expansion.
    u, v, *_ = solve(vs)
    h = plus({}, diff(u, Z), -1)
    plus(h, diff(v, R), -1)
    axes = (Z, R)
    for a, b in splits(vs):
        if len(a) != 1:
            continue
        for i, j in product(range(2), repeat=2):
            f = times(solve(a)[i], solve(b)[j])
            plus(h, diff(diff(f, axes[i]), axes[j]), inv(2) if len(vs) == 2 else 1)
    if len(vs) == 3:
        for idx in product(range(2), repeat=3):
            f = {0: 1}
            for v, i in zip(vs, idx):
                f = times(f, solve((v,))[i])
            for i in idx:
                f = diff(f, axes[i])
            plus(h, f, -1)
    return {(k // Z, (k // R) % 256): x for k, x in h.items()}


@cache
def lj(a):
    return density((a,))


@cache
def bj(a, b):
    return density((a, b))


def terms(w):
    linear = basis(w)
    quadratic = [
        (i, j)
        for m in range(2, w // 2 + 1)
        for i in basis(m)
        for j in basis(w - m)
        if m * 2 < w or i <= j
    ]
    return linear, quadratic


def pivot(row, pivots):
    for i, y in enumerate(row):
        if y % P == 0:
            continue
        if i not in pivots:
            b = inv(y)
            pivots[i] = [(j, t * b % P) for j, t in enumerate(row) if t % P]
            return
        b = y % P
        for j, t in pivots[i]:
            row[j] -= t * b


def expand(rows, col, power, scalar=1, shift=0):
    # Coefficients at x_1=1, x_2=-1+t.
    sparse = [(i, n % P) for i, n in enumerate(col) if n % P]
    for r in range(min(len(rows), power + 1 - shift)):
        y = comb(power, r + shift) * (-1) ** (power - r - shift) * scalar % P
        for i, n in sparse:
            rows[r][i] += y * n


def power(v):
    return v[1] - 2 * (v[0] == 0)


def pair_col(a, b, linear, quadratic, d0=None):
    # Subtract the second-degree residue of each linear input.
    A, B = lj(a), lj(b)
    col = [A.get(i, 0) * B.get(k, 0) + A.get(k, 0) * B.get(i, 0) for i, k in quadratic]
    if linear:
        f = dict(bj(a, b))
        if d0 is not None:
            for c, e in ((a, b), (b, a)):
                p = d0 + 1 - e[0]
                if c[0] == 0 and c[1] <= p:
                    shift = (e[0], mass(a) + mass(b) + 1 - 3 * e[0])
                    plus(f, lj(shift), comb(p, c[1]) * inv(beta))
        col.extend(f.get(t, 0) for t in linear)
    return col


def pairs(w, d, full=False):
    d0 = d - 1
    linear, quadratic = terms(w)
    pivots = {}
    if not full:
        linear = []
    n = len(linear) + len(quadratic)
    assert not full or all(power(v) >= d0 - v[0] for v in letters(w))
    for j in range((d + 1) // 2):
        for l in range(j, d - j):
            rows = [[0] * n for _ in range(d - j - l)]
            for m in range(1, w):
                a = (j, m + 1 - 3 * j)
                b = (l, w - m + 1 - 3 * l)
                if a[1] < 0 or b[1] < 0:
                    continue
                col = pair_col(a, b, linear, quadratic, d0)
                expand(rows, col, power(b))
            for row in rows:
                pivot(row, pivots)
    print(
        "full" if full else "pair",
        w,
        d,
        len(linear),
        len(quadratic),
        len(pivots),
        n - len(pivots),
        flush=True,
    )
    return pivots, n


def triple_col(a, b, linear, quadratic):
    u = (0, 2)
    assert not lj(u)
    A, B = lj(a), lj(b)
    C, D = bj(u, a), bj(u, b)
    f = density((u, a, b))
    return [
        A.get(i, 0) * D.get(k, 0)
        + A.get(k, 0) * D.get(i, 0)
        + C.get(i, 0) * B.get(k, 0)
        + C.get(k, 0) * B.get(i, 0)
        for i, k in quadratic
    ] + [f.get(t, 0) for t in linear]


def triples(w, d0, pivots, n, slots=None):
    # Use a weight-one slot and two slots with positive first index.
    linear, quadratic = terms(w)
    if slots is None:
        slots = [(1, l) for l in range(1, 9)]
    for j, l in slots:
        if len(pivots) == n:
            break
        p = d0 + 2 - j - l
        scalar = p * (p - 1) * inv(2 * beta) % P
        rows = [[0] * n for _ in range(p)]
        for m in range(1, w):
            a = (j, m + 1 - 3 * j)
            b = (l, w - m + 1 - 3 * l)
            if a[1] < 0 or b[1] < 0:
                continue
            col = pair_col(a, b, linear, quadratic)
            expand(rows, col, power(b), scalar, 1)
            if b[1] == 0:
                continue
            b = (b[0], b[1] - 1)
            col = triple_col(a, b, linear, quadratic)
            expand(rows, col, power(b))
        for row in rows:
            pivot(row, pivots)
        print("triple", w, j, l, p, len(pivots), n - len(pivots), flush=True)
    assert len(pivots) == n


if __name__ == "__main__":
    for w in range(4, 59):
        d = ((52 if w <= 53 else 66) + w + 5) // 6
        pivots, n = pairs(w, d)
        assert len(pivots) == n
    for w, h in [(50, 12), (55, 16), (55, 12), (60, 16)]:
        d = w // 5 + h // 2
        pivots, n = pairs(w, d, True)
        if (w, h) == (55, 12):
            assert len(pivots) == 480
            triples(w, d - 1, pivots, n)
        else:
            assert len(pivots) == n

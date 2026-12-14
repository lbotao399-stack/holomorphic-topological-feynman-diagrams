"""Convergent signed shuffles of weight six for the elevated star diagonal."""

from collections import Counter
from itertools import product
from math import prod
import json

from flint import fmpq as Q, fmpq_mat


def words(n):
    for w in product((0, 1, -1), repeat=n):
        if w[0] and w[-1] != 1:
            yield w


def decode(w):
    t = []
    count = 0
    b = 1
    for a in reversed(w):
        count += 1
        if a:
            t.append((count, a * b))
            b = a
            count = 0
    assert count == 0
    return tuple(t)


def encode(t):
    u = ()
    b = 1
    for n, a in t:
        b *= a
        u = (b,) + (0,) * (n - 1) + u
    return u


def shuffle(a, b):
    if not a or not b:
        yield a + b
        return
    for t in shuffle(a[1:], b):
        yield (a[0],) + t
    for t in shuffle(a, b[1:]):
        yield (b[0],) + t


def stuffle(a, b):
    if not a or not b:
        yield a + b
        return
    for t in stuffle(a[1:], b):
        yield (a[0],) + t
    for t in stuffle(a, b[1:]):
        yield (b[0],) + t
    for t in stuffle(a[1:], b[1:]):
        yield ((a[0][0] + b[0][0], a[0][1] * b[0][1]),) + t


def B(p, a):
    return (a,) + (0,) * (p - 1)


def Z(p, a=1, b=1):
    return B(6 - p, a * b) + B(p, a)


Z6 = B(6, 1)
Z33 = "z3*z3"


def equations():
    for p in range(1, 4):
        for u, v in product(words(p), words(6 - p)):
            if p == 3 and u > v:
                continue
            c = Counter(shuffle(u, v))
            for x in stuffle(decode(u), decode(v)):
                c[encode(x)] -= 1
            if all(len(decode(k)) <= 4 for k, x in c.items() if x):
                yield "product", c
            if p >= 2 and u.count(0) == p - 1 and v.count(0) == 5 - p:
                c = Counter(shuffle(u, v))
                c[Z33 if p == 3 else Z6] -= prod(
                    1 if e[0] == 1 else Q(2) ** (1 - len(e)) - 1 for e in (u, v)
                ) * (1 if p == 3 else Q(7, 4))
                yield "single", c
    for w in words(6):
        if -1 in w:
            continue
        t = decode(w)
        if len(t) > 4:
            continue
        c = Counter({w: -Q(2) ** (len(t) - 6)})
        for p in product((1, -1), repeat=len(t)):
            c[encode([(k, x) for x, (k, _) in zip(p, t)])] += 1
        yield "distribution", c


def columns(a):
    r, n = a.rref()
    return [next(j for j in range(a.ncols()) if r[i, j]) for i in range(n)]


def run():
    labels = [w for w in words(6) if len(decode(w)) <= 4] + [Z33]
    assert all(encode(decode(w)) == w for w in labels[:-1])
    loc = {w: i for i, w in enumerate(labels)}

    def array(rows):
        a = fmpq_mat(len(rows), len(loc))
        for i, row in enumerate(rows):
            for w, v in row.items():
                if v:
                    a[i, loc[w]] = v
        return a

    kinds, rows = zip(*equations())
    m = array(rows)
    selected = columns(m.transpose())
    pivots = columns(m)
    n = len(selected)
    assert n == len(pivots)
    square = fmpq_mat([[m[i, j] for j in pivots] for i in selected])
    # All target rows equal zero. No linear independence of zeta values is used.
    targets = array(
        [
            {Z(3): 2, Z33: -1, Z6: 1},
            {Z(4): 1, Z33: -1, Z6: Q(4, 3)},
            {Z(5): 1, Z33: Q(1, 2), Z6: Q(-3, 4)},
            {Z(4, -1): 1, Z(5, -1): 4, Z33: Q(-3, 4), Z6: Q(175, 192)},
        ]
    )
    right = fmpq_mat([[targets[i, j] for i in range(4)] for j in pivots])
    multipliers = square.transpose().solve(right)
    cert = fmpq_mat(4, m.nrows())
    for i, r in enumerate(selected):
        for j in range(4):
            cert[j, r] = multipliers[i, j]
    assert cert * m == targets
    # Compute in the ordered pair zeta(3)^2,zeta(6).
    basis = fmpq_mat(
        [
            [Q(1, 2), Q(-1, 2)],
            [1, Q(-4, 3)],
            [Q(-1, 2), Q(3, 4)],
            [Q(3, 4), Q(-175, 192)],
            [0, 1],
        ]
    )
    H = fmpq_mat([[0, 8, 32, 8, 0]]) * basis
    S = fmpq_mat([[8, Q(20, 3), 0, 0, Q(22, 3)]]) * basis + H * Q(16, 3)
    T = fmpq_mat([[0, 8, 0, 0, 19]]) * basis - H * 8
    assert S == fmpq_mat([[0, Q(80, 3)]]) and T == fmpq_mat([[24, -40]])
    return dict(
        equations=dict(Counter(kinds)),
        columns=m.ncols(),
        rank=n,
        signed_witness=[[i, str(cert[3, i])] for i in range(m.nrows()) if cert[3, i]],
        B4_plus_twice_A5=list(map(str, H.entries())),
        J_L=list(map(str, S.entries())),
        J_XXY=list(map(str, T.entries())),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))

"""Exact transverse Lie, residue and exterior-algebra tests for protected.md."""

from collections import Counter
from itertools import combinations, product
from math import factorial, prod
import json

import sympy as sp
from flint import fmpq_mat as Mat

indices = range(3)


def basis():
    for i, j in product(indices, repeat=2):
        if i != j:
            yield sp.eye(3)[:, i] * sp.eye(3)[j, :]
    yield sp.diag(1, -1, 0)
    yield sp.diag(0, 1, -1)


def angular():
    w = sp.Matrix(sp.symbols("w:3"))
    v = sp.Matrix(sp.symbols("v:3"))
    norm = w.dot(v)
    # Write f/norm^3 by storing f only. Differentiation gives denominator norm^4.
    U = -2 * v

    def b(A):
        return U.cross(A.T * v)

    def V(A, F):
        x = -A * w
        return norm * F.jacobian(w) * x - 3 * x.dot(v) * F

    def db(f):
        return norm * sp.Matrix([f.diff(t) for t in v]) - 3 * w * f

    def curl(F):
        return sum((db(F[j]).cross(sp.eye(3)[:, j]) for j in indices), sp.zeros(3, 1))

    def check(F):
        assert all(t.expand() == 0 for t in F)

    count = 0
    for A in basis():
        check(curl(b(A)) + V(A, U))
        for B in basis():
            comm = A * B - B * A
            k = b(B).dot(A.T * v)
            check(V(B, b(A)) - V(A, b(B)) + norm * b(comm) - db(k))
            count += 1
    return count


def eps(i, j, k):
    return (j - i) * (k - i) * (k - j) // 2


def wedge(a, b):
    if a & b:
        return 0
    return (-1) ** sum(
        (a >> (i + 1)).bit_count() for i in range(b.bit_length()) if (b >> i) & 1
    )


def nz(row):
    return {t: int(x) for t, x in row.items() if x}


def d(key):
    m, p = key
    row = {}
    for i in indices:
        if (m >> i) & 1:
            q = list(p)
            q[i] += 1
            row[m ^ (1 << i), tuple(q)] = wedge(1 << i, m ^ (1 << i))
    return row


def unit(i, j, key):
    m, p = key
    row = Counter()
    if p[j]:
        q = list(p)
        q[j] -= 1
        q[i] += 1
        row[m, tuple(q)] += p[j]
    if (m >> j) & 1:
        k = m ^ (1 << j)
        row[k | (1 << i), p] += wedge(1 << j, k) * wedge(1 << i, k)
    return nz(row)


def apply(op, row):
    out = Counter()
    for t, x in row.items():
        for v, y in op(t).items():
            out[v] += x * y
    return nz(out)


def weight(key):
    return prod(factorial(t) for t in key[1])


def current():
    F = {}
    for i, j in product(indices, repeat=2):
        row = Counter()
        for k, l in product(indices, repeat=2):
            row[1 << k, tuple(int(m == l) + int(m == i) for m in indices)] += eps(
                j, k, l
            )
        F[i, j] = nz(row)
        assert not apply(d, F[i, j])
    for (i, j), u in F.items():
        conv = sp.zeros(3)
        for (m, p), x in u.items():
            k = m.bit_length() - 1
            for l in indices:
                if p[l]:
                    a = next(a for a in indices if p[a] - int(a == l))
                    for t in indices:
                        conv[a, t] += x * p[l] * eps(t, k, l)
        for (a, t), v in F.items():
            h = sum(weight(z) * x * v.get(z, 0) for z, x in u.items())
            assert h == conv[a, t] == 3 * int((i, j) == (a, t)) - int(i == j and a == t)
    return 81


def form_basis(p):
    return [
        (m, (i, j, p - i - j))
        for i in range(p + 1)
        for j in range(p - i + 1)
        for m in range(8)
    ]


def normal(p):
    u = form_basis(p)
    v = form_basis(p + 1)
    D = [d(k) for k in u]
    mat = Mat([[r.get(k, 0) for k in v] for r in D])
    tests = 0
    for key, row in zip(u, D):
        for i, j in product(indices, repeat=2):
            lhs = unit(i, j, key)
            assert apply(d, lhs) == apply(lambda k: unit(i, j, k), row)
            for t, x in lhs.items():
                assert x * weight(t) == unit(j, i, t)[key] * weight(key)
            tests += 1
    return dict(p=p, full=len(u), closed=len(u) - mat.rank(), elementary_actions=tests)


def diff(i):
    return {1 << i: 1, 1 << (i + 3): -1}


def mul(a, b):
    r = Counter()
    for i, x in a.items():
        for j, y in b.items():
            r[i | j] += wedge(i, j) * x * y
    return nz(r)


def directional(row, u, start):
    out = Counter()
    for i, x in row.items():
        for j, c in enumerate(u, start=start):
            if (i >> j) & 1:
                out[i ^ (1 << j)] += x * c * wedge(1 << j, i ^ (1 << j))
    return nz(out)


def spokes():
    # Two leaves and ordinary endpoint, expressed in their nine odd variables.
    P = mul(mul(diff(0), diff(1)), diff(2))
    Q = {k << 3: v for k, v in P.items()}
    direct = {
        sum(1 << (j if j < 3 else j + 3) for j in range(6) if k >> j & 1): x
        for k, x in P.items()
    }
    tests = 0
    for u, v in [
        ((1, 0, 0), (0, 1, 0)),
        ((1, -2, 5), (5, -3, 0)),
        ((1, 1, 1), (-1, -1, -1)),
    ]:
        for a, b in product((False, True), repeat=2):
            p = directional(P, u, 0) if a else P
            q = directional(Q, v, 6) if b else Q
            pair = mul(p, q)
            for c, e in product((False, True), repeat=2):
                d = directional(direct, u, 0) if c else direct
                d = directional(d, v, 6) if e else d
                assert not mul(pair, d)
                tests += 1
    return tests


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                currents=current(),
                angular_pairs=angular(),
                spokes=spokes(),
                forms=[normal(p) for p in range(2, 9)],
            ),
            indent=2,
        )
    )

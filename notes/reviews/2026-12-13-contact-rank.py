"""Absolute traces, both endpoint orders and the two moving-loop configurations."""

from fractions import Fraction as F
from functools import cache
from math import factorial as fac, prod
from itertools import permutations, product
import json
import sympy as s


def first():
    # Three-color pencil. All words of length at most three, then the actual contact.
    A = s.diag(-1, 0, 1)
    B = s.Matrix(((0, 0, 1), (0, 0, 0), (1, 0, 0)))
    D = s.Matrix(((0, 1, 0), (s.Rational(1, 2), 0, 1), (0, s.Rational(1, 2), 0)))
    for size in range(1, 4):
        for w in product(range(2), repeat=size):
            assert s.trace(prod((A, B)[j] for j in w)) == s.trace(
                prod((A, D)[j] for j in w)
            )
    x, y = s.symbols("x y")
    det = s.Matrix([[t**j for j in range(4)] for t in (1, x, 0, y)]).det()
    square = s.integrate(s.expand(det**2), (x, 0, 1), (y, 0, 1))
    delta = s.trace((A * B - B * A) ** 2) - s.trace((A * D - D * A) ** 2)
    assert -2 * delta * square == s.Rational(1, 1050)
    return dict(integral=str(square), difference=str(-2 * delta * square))


def pauli(n):
    # Rightmost spectator acts first. Retain every choice of displaced slot.
    X = s.Matrix(((0, 1), (1, 0))) / 2
    Y = s.Matrix(((0, -s.I), (s.I, 0))) / 2
    Z = s.diag(1, -1) / 2
    t = s.Symbol("t")
    for j in range(n + 1):
        U, V = (Z, Z) if n % 2 else (X, Y)
        for i in range(n + 1):
            A = (X * s.cos(t) + Y * s.sin(t) if i == j else X) if n % 2 else Z
            V = A * V - V * A
        tr = (-1) ** (n + 1) * s.trace(U * V)
        assert s.simplify(2 * tr - (s.cos(t) if n % 2 else s.I)) == 0
    return n + 1


def configs(n):
    L, T = 0, 1
    R = list(range(2, n + 1))
    labels = ["U", L, "V"] + R
    N = n + 2
    E = {key: (i, (i + 1) % N) for i, key in enumerate(labels)}
    yield E | {T: (2, 2)}
    j = 3 if n == 2 else 4
    yield E | {T: (j, j)}


def trace_test(n):
    # Exhaust all cyclic words without repetitions up to and including total length.
    P, Q = configs(n)

    def trace(M, w):
        return all(M[u][1] == M[v][0] for u, v in zip(w, w[1:] + w[:1]))

    differs = 0
    N = n + 3
    tags = list(P)
    for size in range(1, N + 1):
        for w in permutations(range(N), size):
            if min(w) != w[0]:
                continue
            v = tuple(tags[j] for j in w)
            if trace(P, v) != trace(Q, v):
                assert size == N
                differs += 1
    assert differs == 2
    return differs


def chain(M, order, reverse):
    U, V = (M["V"], M["U"]) if reverse else (M["U"], M["V"])
    A = {V: 1}
    for k in reversed(order):
        i, j = M[k]
        B = {}
        for (a, b), x in A.items():
            if j == a:
                B[i, b] = B.get((i, b), 0) + x
            if b == i:
                B[a, j] = B.get((a, j), 0) - x
        A = {k: x for k, x in B.items() if x}
        if not A:
            break
    return A.get(U[::-1], 0)


def total(M, n, rev):
    U, V = (M["V"], M["U"]) if rev else (M["U"], M["V"])

    @cache
    def solve(i, j, mask):
        if not mask:
            return int((i, j) == V)
        t = 0
        for k in range(n + 1):
            if mask >> k & 1:
                a, b = M[k]
                m = mask ^ (1 << k)
                if i == a:
                    t += solve(b, j, m)
                if j == b:
                    t -= solve(i, a, m)
        return t

    return solve(*U[::-1], (1 << (n + 1)) - 1)


@cache
def raw(n, order, rev):
    # Direct input displacements. The first endpoint uses forward elimination;
    # the opposite endpoint uses the last triangle edge.
    if n == 2:
        z = [(0, 1), (1, 0), (0, -1)]
    else:
        assert n == 3
        z = [(0, 0), (2, 0), (1, 0), (3, 1)]
    r = s.symbols("r0:" + str(2 * n))

    def outputs(axis):
        x = [z[i][axis] for i in order]
        a = x[0]
        b = 1
        value = 0
        for j in range(n):
            value += b * (1 - r[2 * j]) * a
            b *= r[2 * j]
            if j < n - 1:
                a = (1 - r[2 * j + 1]) * a + r[2 * j + 1] * x[j + 1]
        return value + b * x[-1], r[-1] * a + (1 - r[-1]) * x[-1]

    P, Q = outputs(0)[rev], outputs(1)[1 - rev]
    f = 2 * P * (3 * Q**2 - 1) if n == 2 else 12 * Q
    ans = F()
    for powers, c in s.Poly(f, *r).terms():
        i, j = powers[-2:]
        t = F(int(c) * fac(i) * fac(j + n - 1), fac(i + j + n + 1))
        for k in range(1, n):
            i, j = powers[2 * k - 2 : 2 * k]
            t *= F(fac(j + 1) * fac(k - 1), (i + n - k + 1) * fac(j + k + 1))
        ans += t
    return ans


def compare(n):
    records = []
    for M in configs(n):
        vals = []
        for rev in (0, 1):
            acc = total(M, n, rev)
            if n <= 6:
                a = [
                    (order, chain(M, order, rev))
                    for order in permutations(range(n + 1))
                ]
                assert sum(v for order, v in a) == acc
            if n <= 3:
                val = sum(v * raw(n, order, rev) for order, v in a if v)
            else:
                val = F(acc * fac(n - 1) ** 2, fac(n) ** 2 * fac(n + 1))
            vals.append((-1) ** ((n + 1) * (1 + rev)) * val)
        assert vals[0] == vals[1]
        records.append(vals[0])
    diff = records[0] - records[1]
    assert diff == {2: F(-1, 15), 3: F(1, 48)}.get(n, F(n + 2, 2 * n * n * fac(n)))
    return [n, *map(str, records), str(diff)]


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                three_colors=first(),
                pauli_cases=sum(pauli(n) for n in range(1, 13)),
                cyclic_disagreements=[trace_test(n) for n in range(2, 6)],
                moving_loop=[compare(n) for n in range(2, 15)],
            ),
            indent=1,
        )
    )

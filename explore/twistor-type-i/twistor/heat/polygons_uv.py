"""Finite checks for open heat edges, exterior signs and the marked box."""

import itertools as it
import json
from math import comb

import sympy as s

R = s.Rational


def tangent(g):
    z = g[1:, 0] / g[0, 0]
    return z, (g[1:, 1:] - z * g[0, 1:]) / g[0, 0]


def wedge_power(t, q):
    sets = list(it.combinations(range(3), q))
    return s.Matrix([[t.extract(rows, cols).det() for cols in sets] for rows in sets])


def contract(v, q):
    cols = list(it.combinations(range(3), q + 1))
    rows = list(it.combinations(range(3), q))
    out = s.zeros(len(rows), len(cols))
    for j, col in enumerate(cols):
        for k in range(q + 1):
            out[rows.index(col[:k] + col[k + 1 :]), j] = (-1) ** k * v[col[k]]
    return out


def frame():
    n = 0
    for seq in [range(6), range(5, -1, -1)]:
        g = s.eye(4)
        for h in seq:
            v = s.eye(4)
            i, j = list(it.combinations(range(4), 2))[h]
            a = s.I**h
            v[i, i] = v[j, j] = R(3, 5)
            v[i, j] = R(-4, 5) * a
            v[j, i] = R(4, 5) / a
            g = g * v
        assert g.H * g == s.eye(4) and g.det() == 1
        for c, t in [(R(5, 13), R(12, 13)), (R(3, 5), R(4, 5))]:
            f = g * s.diag(s.Matrix([[c, -t], [t, c]]), 1, 1)
            z, h = tangent(g)
            w, k = tangent(f)
            N = 1 + (z.H * z)[0]
            M = 1 + (w.H * w)[0]
            C = 1 + (z.H * w)[0]
            assert s.cancel(C * s.conjugate(C) / (M * N)) == c * c
            for q in range(3):
                L = wedge_power(h.H, q)
                U = wedge_power(k.H, q + 1)
                rhs = (
                    (M / N) ** 2
                    * (C / (M * c)) ** (1 - q)
                    * L
                    * contract((w - z).conjugate(), q)
                )
                lhs = t * (g[0, 0] / f[0, 0]) ** 2 * contract([1, 0, 0], q) * U
                assert all(s.cancel(x) == 0 for x in lhs - rhs)
                n += 1
    return n


def density():
    x = s.Symbol("x", positive=True)
    r = s.Symbol("r")
    for b in [0, 1]:
        for m in range(10):
            p = x ** R(b, 2) * s.jacobi(m, 3, b, 2 * x - 1)
            nu = 2 * (m + 2 + R(b, 2)) ** 2 - R(b, 2)
            assert (
                s.expand(
                    2 * x * (1 - x) * p.diff(x, 2)
                    + 2 * (1 - 5 * x) * p.diff(x)
                    + (nu - 8) * p
                    - b * (1 - x) * p / (2 * x)
                )
                == 0
            )
    # Local transport equations as series in the radius.
    a = s.series((7 * s.cot(r) - s.tan(r)) / 2, r, 0, 9).removeO()
    v = s.series(s.tan(r) ** 2 / 2, r, 0, 9).removeO()
    u = s.series(
        (r**7 / (s.sin(r) ** 7 * s.cos(r))) ** R(1, 2) / 48, r, 0, 10
    ).removeO()
    assert s.series(r * u.diff(r) + (r * a - R(7, 2)) * u, r, 0, 10).removeO() == 0

    def step(p, b, i, n):
        rhs = s.series(
            (p.diff(r, 2) / 2 + a * p.diff(r) - (8 + b * v) * p) / u, r, 0, n
        ).removeO()
        return s.series(
            u * sum(rhs.coeff(r, j) * r**j / (i + j) for j in range(n)), r, 0, n
        ).removeO()

    p = [step(u, b, 1, 8) for b in [0, 1]]
    q = [step(p[b], b, 2, 6) for b in [0, 1]]
    assert p[1].subs(r, 0) == p[0].subs(r, 0)
    return dict(
        first_r2=str((p[1] - p[0]).coeff(r, 2)),
        second_r0=str((q[1] - q[0]).subs(r, 0)),
        leading=str(u.subs(r, 0)),
    )


def exterior():
    E = [s.zeros(8) for _ in range(3)]
    for j in range(3):
        for col in range(8):
            if not col >> j & 1:
                E[j][col | 1 << j, col] = (-1) ** ((col % (1 << j)).bit_count())

    def iota(v):
        return sum((a * e.T for a, e in zip(v, E)), s.zeros(8))

    def trace(a):
        return sum((-1) ** j.bit_count() * a[j, j] for j in range(8))

    def slots(seq, m):
        # Auxiliary parameters of parity 1-p are moved to the left.
        # Divide by the same sign on the plain product of the inserts.
        for counts in it.product(range(len(seq) + 1), repeat=m):
            if sum(counts) != len(seq):
                continue
            j = 0
            out = []
            for i, n in enumerate(counts):
                e = (-1) ** (i * (1 - n) % 2) * s.eye(8)
                for k in seq[j : j + n]:
                    e = e * E[k]
                out.append(e)
                j += n
            yield out

    v = s.Matrix([[1, 3, -2], [-2, 2, 5], [0, 1, -1]])
    assert v.det()
    A, B, C = map(iota, v.tolist())
    counts = [0] * 4
    for seq in it.permutations(range(3)):
        sign = int(s.eye(3).extract(list(seq), [0, 1, 2]).det())
        for a, b, c in slots(seq, 3):
            assert trace(a * A * b * B * c * (-A - B)) == 0
            counts[0] += 1
        for a, b, c, d in slots(seq, 4):
            assert trace(a * A * b * B * c * C * d) == sign * v.det()
            counts[1] += 1
    for seq in it.product(range(3), repeat=2):
        for gen in E:
            G = gen * C
            for pos in [0, 1, 2]:
                vals = set()
                for a, b, c in slots(seq, 3):
                    factors = [a, A, b, B, c]
                    factors.insert(1 + 2 * pos, G)
                    val = trace(s.prod(factors))
                    vals.add(val)
                    counts[2] += 1
                assert len(vals) == 1
    t = [s.diag(*[int(i.bit_count() == j) for i in range(8)]) for j in range(3)]
    for i, j in it.product(range(3), repeat=2):
        for q, m in enumerate(t):
            assert (
                trace(E[i] * m * A * E[j] * m * (-A))
                == (-1) ** q * comb(2, q) * v[0, i] * v[0, j]
            )
            counts[3] += 1
    return counts


def box():
    t = s.symbols("t0:4", positive=True)
    p = s.Matrix(t[:3])
    total = sum(t)
    c = 2 * (s.diag(*p) - p * p.T / total)
    assert s.cancel(c.det() - 8 * s.prod(t) / total) == 0
    # Integrate the three heat times by elementary endpoint differences.
    terms = [(1, s.S.One)]
    for j in (3, 2, 1):
        terms = [(z + e, (-1) ** e * a / j) for z, a in terms for e in [0, 1]]
    value = sum(a / z for z, a in terms)
    assert value == R(1, 24)
    return dict(scaled_real=str(-value), scaled_top=str(-value / 8))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(frame=frame(), density=density(), exterior=exterior(), box=box()),
            indent=2,
            sort_keys=True,
        )
    )

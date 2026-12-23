"""Exact transverse overlap rows for all profiles with two higher factors."""

import sys
from array import array
from collections import defaultdict
from math import comb
from pathlib import Path
from runpy import run_path

from flint import nmod_mat

assert sys.argv[1:] in ([], ["--three"])
three = sys.argv[1:] == ["--three"]
binary_rows = run_path(
    str(Path(__file__).with_name("mixed-trace-next.py")),
    init_globals={"trace_prime": 251 if three else 1000003},
)
P = binary_rows["P"]
Y = binary_rows["Y"]
binary = binary_rows["binary"]
inv = binary_rows["inv"]
mat = binary_rows["mat"]
bracket = binary_rows["bracket"]
integral = binary_rows["integral"]
evaluate = binary_rows["evaluate"]

depth = 5 if three else 6
upper = 26 if three else 27
terms = [
    (a, b)
    for m in range(2 * depth + 1)
    for b in range(m // 2 + 1)
    if (a := m - 2 * b) + b <= depth
]
zero = 0 * Y


def gauge_full(n, A, B):
    # Index (a,b) means the coefficient of alpha^a f^b in the
    # normalized potential P_3 + alpha y^2 + f t.
    H = 1 + B * Y**2 + A * Y**3

    def power(i, a, b):
        return (
            zero
            if a < 0 or b < 0 or i < a + b
            else comb(i, a) * comb(i - a, b) * H ** (i - a - b) * Y ** (2 * a)
        )

    J = [(a, b) for a, b in terms if a + 2 * b <= n - 4]
    for v in [*range(1, (n + 2) // 3 + 1), 0]:
        if (n + 2 - 3 * v) % 2:
            continue
        p = (n + 2 - 3 * v) // 2
        W = defaultdict(lambda: zero)
        for j in range(p + v - 1, -1, -1):
            i = j + 1 - p
            V = defaultdict(lambda: zero)
            for a, b in J:
                F = zero if i < 0 else (j + 1) * comb(v, i) * Y**i * power(v - i, a, b)
                m = n - 2 * j - 1 - a - 2 * b
                L = (
                    F
                    + bracket(H, 3, W[a, b], m)
                    + bracket(Y**2, 2, W[a - 1, b], m + 1)
                    + bracket(Y**0, 1, W[a, b - 1], m + 2)
                )
                if j:
                    V[a, b] = -integral(L, m + 1)
                else:
                    V[a, b] = L
            W = V
        yield V
    for q in range((n - 2) // 3 + 1):
        ell = n - 2 - 3 * q
        Ht = 3 * H - Y * H.derivative()
        yield {
            (a, b): -(Y**ell) * (power(q, a, b) * Ht + power(q, a, b - 1)) for a, b in J
        }


def fields_full(J):
    A = J * inv(27) % P
    B = -inv(3) % P
    out = {}
    for n in range(4, upper + 1):
        rows = list(gauge_full(n, A, B))
        gauges = {}
        for a, b in rows[0]:
            m = n - a - 2 * b
            assert all(len(row[a, b]) <= m + 1 for row in rows)
            gauges[a, b] = mat(
                [[int(row[a, b][i]) for i in range(m + 1)] for row in rows]
            )
        D = gauges[0, 0]
        cols = binary["cols"](n)
        assert D == mat([evaluate(L[0], n, A, B) for _, L in cols])
        if n > 4:
            assert gauges[1, 0] == mat([evaluate(L[2], n - 1, A, B) for _, L in cols])
        R, k = D.rref()
        assert k == len(cols)
        slots = [next(j for j in range(n + 1) if R[i, j]) for i in range(k)]
        q = mat([[a[i] for i in slots] for a in D.tolist()])
        q = q.inv()
        # Solve successively with the same minor at this degree.
        for a, b in gauges:
            m = n - a - 2 * b
            if m == n:
                y = mat([evaluate(g, n, A, B) for _, g in binary["KG"](n)])
                assert not any((D * y.transpose()).entries())
                out[m, 0, 0] = y
                continue
            F = nmod_mat(k, (m + 1) // 2, P)
            for i in range(a + 1):
                for j in range(b + 1):
                    if i + j:
                        F += gauges[i, j] * out[m, a - i, b - j].transpose()
            rhs = -(q * F).transpose()
            t = nmod_mat((m + 1) // 2, n + 1, P)
            for li, i in enumerate(slots):
                for row in range(t.nrows()):
                    t[row, i] = rhs[row, li]
            assert not any((D * t.transpose() + F).entries())
            out[m, a, b] = t
    return out


def transformed(data, c, d):
    # G[n,t] gives the degree n-t part after the translation.
    # t here counts powers of h.
    G = {}
    for n in range(4, upper + 1):
        G[n, 0] = mat(
            [
                [
                    comb(n - h, i - h) * pow(d, h, P) * pow(-c * inv(3), i - h, P) % P
                    if i >= h
                    else 0
                    for h in range((n + 1) // 2)
                ]
                for i in range(n + 1)
            ]
        )
        u = c * inv(2 * d) % P
        v = inv(6 * d)
        for t in range(1, min(depth, n - 4) + 1):
            M = nmod_mat(n - t + 1, n - t + 2, P)
            for i in range(n - t + 1):
                M[i, i + 1] = (i + 1) * u * inv(t) % P
                M[i, i] = (n - t + 1 - i) * v * inv(t) % P
            G[n, t] = M * G[n, t - 1]
    out = {}
    for n in range(4, upper + 1):
        for a, b in terms:
            m = n + a + 2 * b
            if m > upper:
                continue
            row = nmod_mat((n + 1) // 2, (m + 1) // 2, P)
            for i in range(a + 1):
                for j in range((a - i) // 2 + 1):
                    t = a - i - 2 * j
                    # h^i fbar^(b+j), with j occurrences of h^2/4
                    coeff = (
                        pow(-d * inv(2), i, P)
                        * pow(inv(d), b + j, P)
                        * comb(b + j, j)
                        * pow(inv(4), j, P)
                        % P
                    )
                    row += coeff * (data[n, i, b + j] * G[m, t])
            out[n, a, b] = row
    return out


def main_full():
    roots = defaultdict(list)
    for c in range(P):
        j = c * (3 - c * c) % P
        if 2 < j < min(P - 2, 1000):
            roots[j].append(c)
    values = sorted(j for j, v in roots.items() if len(v) == 3)[:37]
    assert len(values) == 37
    output = sys.stdout.buffer
    array("I", [depth, upper, len(terms)]).tofile(output)
    for a, b in terms:
        array("I", [a, b]).tofile(output)
    for J in values:
        data = fields_full(J)
        for c in roots[J]:
            d = (c * c - 1) * inv(3) % P
            array("I", [c, d]).tofile(output)
            values = transformed(data, c, d)
            for (n, a, b), row in values.items():
                array("I", [n, a, b]).tofile(output)
                array("I", map(int, row.entries())).tofile(output)


if __name__ == "__main__":
    assert array("I").itemsize == 4
    main_full()

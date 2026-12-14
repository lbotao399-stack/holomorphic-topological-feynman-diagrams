"""Finite differences, ordered traces and exact endpoint polynomial checks."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial as fact
import json
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec

spec = spec_from_file_location(
    "ordered", Path(__file__).with_name("ordered-character.py")
)
oc = module_from_spec(spec)
spec.loader.exec_module(oc)


def difference(k, n):
    return [(-1) ** (k - i) * comb(k, i) if i <= k else 0 for i in range(n)]


def matrices(m):
    p = (m + 2) // 2
    q = m + 1 - p
    n = p + 1
    a = [2 * i - p for i in range(n)]
    u = difference(p, n)
    v = difference(q, n)
    # The traceless diagonal is A/2; the test matrices here use integers.
    # Divide the endpoint trace by 2^m p!q! to restore the displayed A,U,V.
    A = {(i, i): x for i, x in enumerate(a) if x}
    U = {
        (j, i): u[i] * v[j] * (i - j)
        for i, j in product(range(n), repeat=2)
        if i != j and u[i] * v[j]
    }
    V = {(i, j): 1 for i, j in product(range(n), repeat=2) if i != j}
    powers = [{(i, i): 1 for i in range(n)}]
    for _ in range(m):
        powers.append(oc.multiply(powers[-1], A))
    mixed = [oc.multiply(U, z) for z in powers]
    other = [oc.multiply(V, z) for z in powers]
    tests = 0
    for i in range(m + 1):
        assert oc.trace(U, powers[i]) == 0
        for j in range(m + 1 - i):
            expected = 0
            if (i, j) == (p - 1, q):
                expected = 1
            if (i, j) == (p, q - 1):
                expected = -1
            assert oc.trace(mixed[i], other[j]) == expected * 2 ** (i + j) * fact(
                p
            ) * fact(q)
            tests += 1
    first, second = U, V
    for _ in range(m):
        first, second = oc.comm(A, first), oc.comm(A, second)
    count = oc.trace(U, second)
    assert count == (-1) ** m * oc.trace(V, first)
    color = F(count, 2**m * fact(p) * fact(q))
    assert color == (-1) ** q * comb(m + 1, p)
    return tests, n, color


def endpoint(m):
    # Product polynomial and direct moments via all monomials of degree <=2.
    coefficients = [1]
    for t in range(1, m + 1):
        coefficients = [
            a - t * b for a, b in zip([0] + coefficients, coefficients + [0])
        ]
    for _ in range(m - 2):
        coefficients = [i * v for i, v in enumerate(coefficients) if i]
    values = range(1, m + 1)
    avg = F(0)
    for order, coeff in enumerate(coefficients):
        for seq in product(values, repeat=order):
            term = F(coeff * fact(m - 1), fact(m - 1 + order))
            for x in seq:
                term *= x
            for x in set(seq):
                term *= fact(seq.count(x))
            avg += term
    assert avg == -F(fact(m), 12)
    return avg**2 / fact(m - 1) ** 2


def polarizations(m):
    # D(x_i)=R(x_i)T(x_i), R,T independent odd degree m-1.
    # Direct determinant by fraction-free row differences on the power table.
    rows = [[x**k for k in range(m)] for x in range(1, m + 1)]
    pivots = []
    while rows:
        pivots.append(rows[0][0])
        rows = [
            [b - a for a, b in zip(rows[j - 1][1:], rows[j][1:])]
            for j in range(1, len(rows))
        ]
    assert pivots == [fact(k) for k in range(m)]
    # Scalar order interleaves R,T in the exterior product, then additional
    # factors are paired with their own affine factor in each endpoint.
    volume = 1
    for x in pivots:
        volume *= x * x
    return volume


def main():
    trials = 0
    values = []
    for n in range(2, 31):
        m = n + 1
        count, nc, color = matrices(m)
        trials += count
        measure = endpoint(m)
        assert measure == F(m * m, 144)
        assert polarizations(m) > 0
        value = (-1) ** m * color * measure
        if n <= 12 or n == 30:
            values.append(
                {
                    "order": n,
                    "rank": nc,
                    "slots": m + 2,
                    "color": int(color),
                    "coefficient": str(value),
                }
            )
    print(
        json.dumps(
            {
                "minimum_n": 2,
                "maximum_n": 30,
                "mixed_trace_tests": trials,
                "values": values,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()

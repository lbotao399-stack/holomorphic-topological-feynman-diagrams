"""Exact graph, elementary-frame and finite separation checks."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial, prod
from collections import Counter
from json import dumps

import sympy as s


def graph_census(n, max_edges):
    # Disk vertices are 0,...,a-1. The two sorts of loops are independent.
    counts = Counter()
    for a in range(1, n + 1):
        candidates = [(i, j, 1) for i, j in combinations_with_replacement(range(a), 2)]
        candidates += [(i, j, 2) for i, j in combinations_with_replacement(range(n), 2)]
        for e in range(n - 1, max_edges + 1):
            for edges in combinations_with_replacement(candidates, e):
                classes = list(range(n))
                open_classes = list(range(a))
                closed_degree = [0] * n
                eo = 0
                for i, j, w in edges:
                    if classes[i] != classes[j]:
                        classes = [
                            classes[i] if q == classes[j] else q for q in classes
                        ]
                    if w == 1:
                        eo += 1
                        if open_classes[i] != open_classes[j]:
                            open_classes = [
                                open_classes[i] if q == open_classes[j] else q
                                for q in open_classes
                            ]
                    else:
                        closed_degree[i] += 1
                        closed_degree[j] += 1
                if len(set(classes)) > 1:
                    continue
                # Supply precisely enough external flux flags to reach trivalence.
                b = sum(max(0, 3 - q) for q in closed_degree[a:])
                H = sum(w for _, _, w in edges) - a - 2 * (n - a) + b
                c = len(set(open_classes))
                u = eo - a + c
                v = e - eo - c - (n - a) + 1
                assert min(u, v) >= 0 and H == c - 2 + u + 2 * v + b and H >= -1
                assert (H == -1) == (eo == e == n - 1 and a == n)
                counts[H] += 1
    assert counts[-1] == (1 if n == 1 else n ** (n - 2))
    return dict(
        vertices=n, connected=sum(counts.values()), H=dict(sorted(counts.items()))
    )


def segment_basis(m, n, end):
    # c=t*end, lambda=t. Evaluate averages directly on R=c^m, p=c^n.
    def average(power, extra=0):
        return F(end**power, power + extra + 1)

    return -2 * n * (average(m) * average(n - 1, 1) - average(m, 1) * average(n - 1))


def profile(d):
    # Unknown R of degree <=d. Fixed p has derivative of exact degree d.
    p = [(-2) ** n * n for n in range(d + 2)]
    derivatives = s.Matrix([(i + 1) * p[i + 1] for i in range(d + 1)])
    rows = []
    for end in range(-d - 1, d + 2):
        rows.append(
            [
                sum(p[n] * segment_basis(m, n, end) for n in range(1, d + 2))
                for m in range(d + 1)
            ]
        )
    M = s.Matrix(rows)
    assert M * derivatives == s.zeros(M.rows, 1) and M.to_DM().rank() == d
    test = segment_basis(d, d + 2, 1)
    assert test == F(-2, (d + 1) * (d + 2) * (d + 3))
    return dict(max_degree=d, rank=d, residue=str(test))


def rotations(d):
    grid = [(a, b) for a in range(d + 1) for b in range(d + 1 - a)]
    # Columns evaluate dehomogenized powers in the monomial basis.
    mat = s.Matrix([[a**i * b**j for i, j in grid] for a, b in grid])
    determinant = int(mat.to_DM().det())
    assert abs(determinant) == prod(factorial(a) * factorial(b) for a, b in grid)
    # Extract degree r using the degree-d finite list, including frequencies of lower monomials.
    phases = 3 * d + 1
    for r in range(1, d + 1):
        retained = [
            (i, j, k)
            for i in range(r + 1)
            for j in range(r + 1 - i)
            for k in range(r + 1 - i - j)
            if (2 * k - i - j - 2 * r) % phases == 0
        ]
        assert retained == [(0, 0, r)]
        # Laurent expansion (cos(theta) z3 + sin(theta) z2)^r.
        # Discrete signed frequency times i differentiates at zero.
        modulus = 2 * d + 1
        for j in range(r + 1):
            raw = 0
            for b in range(j + 1):
                for e in range(r - j + 1):
                    frequency = (r - 2 * b - 2 * e + d) % modulus - d
                    raw += (
                        comb(r, j) * comb(j, b) * (-1) ** b * comb(r - j, e) * frequency
                    )
            # The omitted overall factor is i^(1-j)/2^r.
            assert raw == (2**r * r if j == 1 else 0)
    return dict(
        max_degree=d,
        points=len(grid),
        monomials=comb(d + 3, 3),
        volume_bits=determinant.bit_length(),
    )


def finite(k):
    # The frame L=I+z3 J has degree 1. Its adjoint on J^t has top degree k.
    I = s.eye(k)
    J = sum((I[:, i] * I[:, i + 1].T for i in range(k - 1)), s.zeros(k))
    z = s.Symbol("z")
    L = I + z * J
    power = (L * J.T * L.inv()).applyfunc(s.expand)
    D = power.applyfunc(lambda elem: elem.coeff(z, k))
    E = I[:, 0] * I[:, -1].T
    assert D == (-1) ** (k - 1) * E
    V = E.T
    U = (I + V) * E * (I - V)
    response = int(2 * s.trace(U * (D * V - V * D)))
    assert response == 4 * (-1) ** k
    # Both constant shifts have scalar common centralizer by direct rank.
    columns = []
    for i in range(k):
        for j in range(k):
            T = I[:, i] * I[:, j].T
            columns.append(list(T * J - J * T) + list(T * J.T - J.T * T))
    rank = s.Matrix(columns).to_DM().rank()
    assert rank == k * k - 1
    for N in range(2, 10):
        degree = k * N
        weights = [
            F((-1) ** (j + 1) * comb(degree, j), j) for j in range(1, degree + 1)
        ]
        weights.insert(0, -sum(weights))
        for m in range(degree + 1):
            assert sum(w * j**m for j, w in enumerate(weights)) == int(m == 1)
    return dict(k=k, shift_rank=rank, adjoint_degree=k, coincident_response=response)


if __name__ == "__main__":
    print(
        dumps(
            dict(
                max_internal_edges=6,
                multigraphs=[graph_census(n, 6) for n in range(1, 5)],
                elementary_profiles=[profile(d) for d in range(13)],
                rotations=[rotations(d) for d in range(1, 13)],
                finite=[finite(k) for k in range(2, 10)],
                interpolation_N=list(range(2, 10)),
            ),
            indent=2,
        )
    )

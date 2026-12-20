"""Independent rational finite fibres of the two M5 ground-state rings.

Requires SymPy. Enable assertions. The two presentations are obtained
without taking eigenvalues of free fields or enumerating necklaces.
"""

import itertools
from math import comb, gcd

import sympy as s


def equations(N, M, quantum):
    g = gcd(N, M)
    a = s.Rational(M, N)
    variables = s.symbols(f"u{g + 1}:{N + 1}")
    u = [1, 0] + [j + 1 if quantum else 0 for j in range(2, g + 1)]
    u += list(variables)
    if not quantum:
        # E D' = a E' D. Compute the entire tail segment in the quotient.
        f = [1]
        for j in range(1, M + N):
            f.append(
                s.expand(
                    sum(
                        ((a + 1) * i - j) * u[i] * f[j - i]
                        for i in range(2, min(j, N) + 1)
                    )
                    / s.Integer(j)
                )
            )
        return variables, f[M + 1 :]

    # Center P and Q. For any term x^(M-k) of Q, compute the
    # coefficient at x^(M+N-j-1) of the difference of the shifted products.
    def coefficient(j, k):
        return sum(
            (
                2
                * u[i]
                * s.binomial(N - i, t)
                * (-a / 2) ** t
                * s.binomial(M - k, j + 1 - i - k - t)
                * s.Rational(1, 2) ** (j + 1 - i - k - t)
            )
            for i in range(min(j - k, N) + 1)
            if (j - i - k) % 2 == 0
            for t in range(j + 2 - i - k)
        )

    v = [1]
    relations = []
    for j in range(1, M + N):
        rhs = s.expand(sum(v[k] * coefficient(j, k) for k in range(len(v))))
        if j <= M:
            assert coefficient(j, j) == -j
            v.append(rhs / s.Integer(j))
        else:
            relations.append(rhs)
    assert v[1] == 0
    return variables, relations


def standard(forms, variables):
    gb = s.groebner(forms, *variables, domain=s.QQ, order="grevlex")
    leading = [f.LM(order=gb.order).exponents for f in gb.polys]
    assert gb.is_zero_dimensional
    bounds = [
        min(x[j] for x in leading if x[j] and sum(x) == x[j])
        for j in range(len(variables))
    ]
    basis = [
        x
        for x in itertools.product(*(range(k) for k in bounds))
        if all(any(i < j for i, j in zip(x, y)) for y in leading)
    ]
    return gb, basis


def primitive(gb, basis, variables):
    # Squarefree characteristic polynomial of multiplication by one
    # explicitly specified linear combination certifies a reduced fibre.
    z = sum((i + 1) * v for i, v in enumerate(variables))
    cols = []
    for row in basis:
        monomial = s.prod(v**i for i, v in zip(row, variables))
        remainder = s.Poly(gb.reduce(s.expand(z * monomial))[1], *variables)
        cols.append([remainder.coeff_monomial(col) for col in basis])
    f = s.Matrix(cols).charpoly()
    assert f.degree() == len(basis)
    assert s.gcd(f, f.diff()).degree() == 0


def replay(N, M):
    g = gcd(N, M)
    n, m = N // g, M // g
    count = (comb(n + m, n) // (n + m)) ** g
    for quantum in (False, True):
        variables, forms = equations(N, M, quantum)
        gb, basis = standard(forms, variables)
        assert len(basis) == count
        if quantum:
            primitive(gb, basis, variables)
    print(
        N, M, "gcd", g, "C2 length", count, "Zhu squarefree degree", count, flush=True
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for ranks in [(4, 6), (6, 4), (6, 9), (6, 8), (6, 10), (8, 12)]:
        replay(*ranks)

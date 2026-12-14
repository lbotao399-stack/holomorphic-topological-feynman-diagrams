"""Exact mixed transfers from Taylor mode sums, graded contractions and cyclic determinants."""

from fractions import Fraction as F
from functools import cache
from itertools import product, permutations
from math import prod, comb
from json import dumps
import sympy as s


def contractions():
    # Object 0 is a one-dimensional D3 line. Object 1 is the auxiliary doublet.
    zero, aux = s.zeros(1), s.Matrix([[0, 1], [0, 0]])
    delta = (zero, aux)
    parities = ([0], [0, 1])

    def differential(x, p, a, b):
        return delta[a] * x - (-1) ** p * x * delta[b]

    def homotopy(x, p, a, b):
        return (delta[a].T * x + (-1) ** p * x * delta[b].T) / (a + b)

    def strace(x, a):
        return sum((-1) ** p * x[i, i] for i, p in enumerate(parities[a]))

    def basis(a, b):
        for i, p in enumerate(parities[a]):
            for j, q in enumerate(parities[b]):
                unit = s.zeros(len(parities[a]), len(parities[b]))
                unit[i, j] = 1
                yield unit, (p + q) % 2

    operators = adjoints = 0
    for a, b in [(0, 1), (1, 0), (1, 1)]:
        for X, p in basis(a, b):
            Y = homotopy(X, p, a, b)
            assert homotopy(Y, 1 - p, a, b) == 0 * X
            assert (
                differential(Y, 1 - p, a, b)
                + homotopy(differential(X, p, a, b), 1 - p, a, b)
                == X
            )
            if a == 0:
                assert homotopy(-((-1) ** p) * X * aux, 1 - p, a, b) == X * aux * aux.T
            operators += 1
            for Z, q in basis(b, a):
                assert strace(Y * Z, a) == (-1) ** p * strace(
                    X * homotopy(Z, q, b, a), a
                )
                adjoints += 1
    possible = 0
    for M in range(1, 26):
        for A in range(26):
            for Ma in range(M + 1):
                for tags in range(Ma + A + 1):
                    if 2 * (tags - M) + tags == Ma + 3 * A:
                        assert tags == M + A and Ma == M
                        possible += 1
    assert possible == 25 * 26
    return dict(basis_tests=operators, adjoint_tests=adjoints, counts=possible)


@cache
def weak(d, l):
    if l == 1:
        return ((d,),)
    return tuple((i, *rest) for i in range(d + 1) for rest in weak(d - i, l - 1))


def trace(q, alpha, p):
    # For one normal coordinate, follow every monomial w^n around the cycle.
    # The input power on gap j is n+offset[j]. Absorb the tag displacement sign.
    shift = 0
    args = []
    scale = F(1)
    for qi, a, m in zip(q[::-1], alpha[::-1], p[::-1]):
        args.append((shift, m))
        shift -= m
        scale *= qi**shift * (1 - qi) ** m
        shift += a
    assert shift == 0
    # Sum the diagonal polynomial in n exactly using forward differences.
    values = [
        prod(comb(n + j, m) if n + j >= m else 0 for j, m in args)
        for n in range(sum(alpha) + 1)
    ]
    Q = prod(q)
    total = 0
    while values:
        total += scale * values[0]
        scale *= Q / (1 - Q)
        values = [y - x for x, y in zip(values, values[1:])]
    return total


def rows(q):
    # Solve the fixed point equations directly.
    l = len(q)
    K = s.zeros(l)
    for i, qi in enumerate(q):
        K[i, (i + 1) % l] += 1
        K[i, i] -= s.Rational(qi)
    R = K.inv() * s.diag(*(s.Rational(1 - qi) for qi in q))
    return tuple(tuple(F(x) for x in row) for row in R.tolist())


def orbit(r, alpha):
    l = len(r)
    answer = {(0,) * l: F(1)}
    for row, power in zip(r, alpha):
        for _ in range(power):
            nxt = {}
            for p, x in answer.items():
                for i, coef in enumerate(row):
                    key = (*p[:i], p[i] + 1, *p[i + 1 :])
                    nxt[key] = nxt.get(key, 0) + x * coef
            answer = nxt
    return answer


def modes(l, degree):
    tested = 0
    for q in [(F(1, 2),) * l, tuple(F(i + 1, i + 3) for i in range(l))]:
        r = rows(q)
        assert all(sum(row) == 1 for row in r)
        for d in range(degree + 1):
            for alpha in weak(d, l):
                expected = orbit(r, alpha)
                for p in weak(d, l):
                    assert trace(q, alpha, p) == expected[p]
                    tested += 1
    return dict(length=l, degree=degree, entries=tested)


def affine():
    # Multiply the original auxiliary matrix units and trace actual color matrices.
    def unit(n, i, j):
        m = s.zeros(n)
        m[i, j] = 1
        return m

    F1 = unit(4, 0, 1) - unit(4, 2, 3)
    F2 = unit(4, 0, 2) + unit(4, 1, 3)
    F3 = unit(4, 3, 0)
    fields = [F1, F2, F3]
    colors = [unit(2, 0, 1), unit(2, 1, 0), unit(2, 0, 0)]
    # Only one copy of each scalar contributes. All assignments to a repeated
    # color gap cancel under the alternating auxiliary trace.
    T = {}
    for a, b, c in permutations(range(3)):
        multiplier = int(s.trace(fields[a] * fields[b] * fields[c]))
        for gaps in product(range(3), repeat=3):
            xyz = (a, b, c)
            factors = []
            for j in range(3):
                items = [colors[x] for x, g in zip(xyz, gaps) if g == j]
                mats = list(permutations(items))
                factors.append(
                    sum((prod(seq, start=s.eye(2)) for seq in mats), s.zeros(2))
                    / len(mats)
                )
            coeff = multiplier * s.trace(prod(factors, start=s.eye(2)))
            T[gaps] = T.get(gaps, 0) + F(coeff)
    assert sum(x != 0 for x in T.values()) == 6
    values = []
    for q in [
        (F(1, 2),) * 3,
        (F(2, 3), F(1, 7), F(5, 9)),
        (F(99, 100), F(4, 5), F(1, 21)),
    ]:
        r = rows(q)
        factor = sum(
            F(x, 3) * prod(r[i][g] for i, g in enumerate(gaps)) for gaps, x in T.items()
        )
        assert factor == prod(1 - x for x in q) / (1 - prod(q))
        values.append(str(factor))
    return values


def cutoff(m):
    # Build the determinant series at total count no larger than m on each
    # edge by multiplying three series of one-coordinate responses.
    def shift(j):
        return tuple(int(i == j) for i in range(3))

    zero = (0, 0, 0)
    poly = {}
    # r_ji = heat trace with one monomial at vertex j, one derivative on edge i.
    for gaps in permutations(range(3)):
        sign = (-1) ** sum(gaps[a] > gaps[b] for a in range(3) for b in range(a + 1, 3))
        current = {zero: sign}
        for vertex, gap in enumerate(gaps):
            terms = {}
            for degree in range(m + 2):
                # Evaluate the trace by starting w^degree immediately before edge 3.
                # The exterior sum at this normal coordinate contributes 1-Q.
                n = degree
                regional = [0] * 3
                scalar = 1
                for edge in reversed(range(3)):
                    if edge == gap:
                        scalar *= n
                        n -= 1
                    regional[edge] = n
                    if edge == vertex:
                        n += 1
                if scalar == 0:
                    continue
                for x, y in product(range(2), repeat=2):
                    # (1-q_gap)(1-Q)
                    term = tuple(g + x + z * y for g, z in zip(regional, shift(gap)))
                    if max(term) <= m:
                        terms[term] = terms.get(term, 0) + scalar * (-1) ** (x + y)
            tmp = {}
            for a, p in current.items():
                for b, r in terms.items():
                    both = tuple(i + j for i, j in zip(a, b))
                    if max(both) <= m:
                        tmp[both] = tmp.get(both, 0) + p * r
            current = {k: v for k, v in tmp.items() if v}
        for a, p in current.items():
            poly[a] = poly.get(a, 0) + p

    def evaluate(profile):
        return sum(
            x * prod(profile[i][j] for i, j in enumerate(a)) for a, x in poly.items()
        )

    hard = [F(1)] * (m + 1)
    ramp = [F(m + 1 - j, m + 1) for j in range(m + 1)]
    soft = [[x**j for x in ramp] for j in (2, 3, 4)]
    unequal = evaluate(soft)
    assert evaluate([hard] * 3) == 1 and evaluate([ramp] * 3) == F(1, (m + 1) ** 2)
    assert unequal == sum(
        prod((f + [0])[j] - (f + [0])[j + 1] for f in soft) for j in range(m + 1)
    )
    return dict(
        max_count=m, hard=1, ramp=str(evaluate([ramp] * 3)), unequal=str(unequal)
    )


if __name__ == "__main__":
    print(
        dumps(
            dict(
                contraction=contractions(),
                Taylor=[
                    modes(l, d) for l, d in enumerate((0, 10, 8, 6, 5, 4), start=0) if l
                ],
                affine=affine(),
                cutoffs=[cutoff(m) for m in range(10)],
            ),
            indent=2,
        )
    )

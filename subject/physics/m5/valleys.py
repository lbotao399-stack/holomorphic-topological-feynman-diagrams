"""Exact finite tests for ordered Miura periods and terminal-label relations."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, gcd, prod


def determinant(matrix):
    # Fraction-free elimination for integer entries, also valid for rational entries.
    a = [list(row) for row in matrix]
    n = len(a)
    last = sign = 1
    for j in range(n - 1):
        top = next((r for r in range(j, n) if a[r][j]), None)
        if top is None:
            return 0
        if top != j:
            a[top], a[j] = a[j], a[top]
            sign = -sign
        for r in range(j + 1, n):
            for k in range(j + 1, n):
                value = a[r][k] * a[j][j] - a[r][j] * a[j][k]
                if isinstance(value, int) and isinstance(last, int):
                    assert value % last == 0
                    a[r][k] = value // last
                else:
                    a[r][k] = Fraction(value, last)
        last = a[j][j]
    return sign * a[-1][-1]


def polynomial(a, b):
    # Expand every (u_i-u_{i+1})^b_i, with both outer positions equal to one.
    n = len(a)
    for powers in product(*(range(i + 1) for i in b)):
        c = prod((-1) ** k * comb(i, k) for i, k in zip(b, powers, strict=True))
        word = tuple(a[i] + powers[i] + b[i + 1] - powers[i + 1] for i in range(n))
        yield word, c


def orders(n, k):
    # Simplices with the common minimum first, and arbitrary interleaving of arms.
    for left in combinations(range(1, n), k - 1):
        lo = hi = k - 1
        order = [lo]
        for j in range(1, n):
            if j in left:
                lo -= 1
                order.append(lo)
            else:
                hi += 1
                order.append(hi)
        yield order


def moment(poly, n, k, j):
    # Integrate the signed gap D_j, with j counted from zero.
    total = Fraction()
    for order in orders(n, k):
        for word, c in poly:
            for m, sg in ((j - 1, 1), (j, -1)):
                den = 1
                height = 0
                for i in order:
                    height += word[i] + 1 + int(i == m)
                    den *= height
                total += Fraction(sg * c, den)
    return total


def gamma(i):
    return factorial(i - 1)


def predicted(a, b):
    n = len(a)
    value = Fraction(gamma(n + 1 + sum(b)) * prod(gamma(j + 1) ** (n - 1) for j in b))
    for i in range(n):
        for j in range(i, n):
            x = j + 1 - i + sum(a[i : j + 1]) + sum(b[i + 1 : j + 1])
            value *= Fraction(gamma(x), gamma(x + b[i] + b[j + 1] + 2))
    return value


def integer_tests():
    cases = Counter()
    for n in range(1, 7):
        for trial in range(5):
            a = [(trial * (i + 1) + i * i) % 4 for i in range(n)]
            b = [0] * (n + 1)
            if trial == 1:
                b = [1] * (n + 1)
            elif trial:
                b = [(i + trial) % 3 if i % 2 == 0 else 0 for i in range(n + 1)]
            poly = list(polynomial(a, b))
            rows = [
                [(-1) ** sum(b[k:]) * moment(poly, n, k, j) for j in range(n)]
                for k in range(1, n + 1)
            ]
            assert determinant(rows) == predicted(a, b)
            cases[n] += 1
    print("direct simplex determinants by screening count", sorted(cases.items()))


def collapsed_chains():
    # At u_k=0 the monomial terms with exponent zero there give the residue.
    # The remaining variables are integrated in the two ordered arms.
    tests = 0
    for n in range(1, 7):
        for k in range(n):
            for s in (1, 2):
                a = [s * ((i - k) % 3) for i in range(n)]
                b = [s] * (n + 1)
                direct = Fraction()
                for word, coeff in polynomial(a, b):
                    if word[k]:
                        continue
                    denominator = 1
                    for arm in (range(k - 1, -1, -1), range(k + 1, n)):
                        h = 0
                        for i in arm:
                            h += word[i] + 1
                            denominator *= h
                    direct += Fraction((-1) ** sum(b[k + 1 :]) * coeff, denominator)
                formula = Fraction(1)
                for arm in (range(k - 1, -1, -1), range(k + 1, n)):
                    x = 0
                    for i in arm:
                        x += a[i] + 1 + s
                        formula *= Fraction(gamma(x) * gamma(1 + s), gamma(x + 1 + s))
                assert direct == formula > 0
                tests += 1
    print("direct collapsed-chain residues", tests)


def factors(seq):
    # Coefficients in decreasing powers of the indicial variable.
    out = [1]
    for x in seq:
        out = [u + x * v for u, v in zip(out + [0], [0] + out, strict=True)]
    return out


def matrix_tests(labels, M):
    N = len(labels)
    p, d = N, M
    a = labels[1:]
    b = [sum((N - i) * x for i, x in enumerate(labels) if i) - d * (N - 1)]
    for x in a:
        b.append(b[-1] - p * x + d)
    assert b[-1] - b[0] == p * labels[0] - d
    # Unit shifts on earlier derivatives, in the original Miura order.
    plus = [factors([v + d for v in b[:i]] + b[i + 1 :]) for i in range(N)]
    minus = [factors([v - d for v in b[:i]] + b[i + 1 :]) for i in range(N)]
    R = [factors([v + d for v in b[:i]] + b[i + 2 :]) for i in range(N - 1)]
    for i in range(N - 1):
        assert [x - y for x, y in zip(plus[i], plus[i + 1], strict=True)] == [0] + [
            -p * a[i] * z for z in R[i]
        ]
    first = prod(b[j] + d - b[m + 1] for j, m in combinations(range(N - 1), 2))
    assert first and determinant(R) == first
    out = [
        [x - y for x, y in zip(row[1:], minus[-1][1:], strict=True)]
        for row in minus[:-1]
    ]
    last = (-1) ** (N - 1) * prod(b[j] - b[m] - d for j, m in combinations(range(N), 2))
    assert determinant(out) == last
    assert bool(last) == bool(labels[0])
    if not labels[0]:
        assert all(
            sum(c * (-b[-1]) ** (N - 1 - j) for j, c in enumerate(row)) == 0
            for row in minus
        )
        # A common linear factor and independence after removing the final column.
        assert N == 2 or determinant([row[:-1] for row in out[:-1]])
    # Cyclic label changes preserve the multiset of shifted roots.
    start = next(i for i, x in enumerate(labels) if x)
    new = labels[start:] + labels[:start]
    bb = [sum((N - i) * x for i, x in enumerate(new) if i) - d * (N - 1)]
    for x in new[1:]:
        bb.append(bb[-1] - p * x + d)
    assert sorted(bb) == sorted(b)
    return not labels[0]


def compositions(M, N):
    for cuts in combinations(range(1, M + N), N - 1):
        bounds = (0,) + cuts + (M + N,)
        yield tuple(bounds[i + 1] - bounds[i] - 1 for i in range(N))


def admissible(value, q):
    # Argument value/q of a gamma factor.
    return value > 0 or value % q != 0


def alcove_tests():
    counts = Counter()
    for N in range(2, 9):
        for M in range(2, 15 - N):
            if gcd(N, M) != 1:
                continue
            q = N + M
            for labels in compositions(M, N):
                counts["all"] += 1
                if sum(i * v for i, v in enumerate(labels)) % N == 0:
                    counts["neutral"] += 1
                if matrix_tests(labels, M):
                    counts["affine"] += 1
                for i in range(1, N):
                    for j in range(i, N):
                        length = j - i + 1
                        x = length * q - N * (sum(labels[i : j + 1]) + length - 1)
                        assert admissible(x, q) and admissible(x + 2 * q - 2 * N, q)
                        if length <= N - 2:
                            # Collapsed chains, then ordinary root steps with a positive tip.
                            assert admissible(x - N, q) and admissible(x + q - 2 * N, q)
                            if labels[i] or labels[j]:
                                assert admissible(x + q - N, q)
                counts["finite nulls"] += labels[1:].count(0)
    print("coprime ranks 2 through 8 and N+M through 14", sorted(counts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    integer_tests()
    collapsed_chains()
    alcove_tests()

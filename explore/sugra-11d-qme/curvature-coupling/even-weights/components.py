"""Linear smooth vacuum jets and an explicit cycle subtraction, exact over Q."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, prod
import json


def letters(s, mask):
    # Complementary coefficient forms, species nu, mu[5], gamma[5], beta.
    for i in range(6):
        if not mask >> i & 1:
            yield i, s, mask ^ (1 << i), (-1) ** (mask % (1 << i)).bit_count()
    if s == 0:
        for i in range(5):
            yield 6 + i, 1 + i, mask, (-1) ** mask.bit_count()
    elif 6 <= s <= 10:
        yield s, 11, mask, (-1) ** mask.bit_count()


def squares():
    # Verify every coefficient of the square on 2-jets.
    for s, m in product(range(12), range(64)):
        terms = defaultdict(int)
        for i, t, n, a in letters(s, m):
            for j, u, o, b in letters(t, n):
                terms[min(i, j), max(i, j), u, o] += a * b
        assert not any(terms.values())


def linear(d):
    # Divided powers. A homogeneous coefficient degree d maps to d-1.
    # The even source includes nu and gamma with even complementary forms.
    ranks = [0, 0]
    pivots = {}
    for word in combinations_with_replacement(range(11), d):
        monomial = {i: word[:j] + word[j + 1 :] for j, i in enumerate(word)}
        for s, m in product(range(12), range(64)):
            parity = (m.bit_count() + (1 <= s <= 5 or s == 11)) % 2
            col = {
                (monomial[i], n, t): a for i, t, n, a in letters(s, m) if i in monomial
            }
            while col:
                p = max(col)
                if p not in pivots:
                    assert abs(col[p]) == 1
                    pivots[p] = {r: a * col[p] for r, a in col.items()}
                    ranks[parity] += 1
                    break
                factor = col[p]
                for r, a in pivots[p].items():
                    v = col.get(r, 0) - a * factor
                    if v:
                        col[r] = v
                    elif r in col:
                        del col[r]
    return ranks


def vacuum(d):
    # Dimension of divergence-free holomorphic coefficients c of degree d.
    dim = 5 * comb(d + 4, 4) - comb(d + 3, 4)
    # Zero weights for the four traceless diagonal fields.
    entries = []
    for word in combinations_with_replacement(range(5), d):
        for i in range(5):
            exponents = [word.count(j) for j in range(5)]
            if len({a - (i == j) for j, a in enumerate(exponents)}) == 1:
                entries.append((exponents, i))
    if entries:
        assert len(entries) == 5
        # Divergence and all off-diagonal linear brackets on this residual.
        A = defaultdict(lambda: [0] * len(entries))
        for k, (x, i) in enumerate(entries):
            A["div"][k] += x[i]
            for u, v in product(range(5), repeat=2):
                if u == v:
                    continue
                if x[v]:
                    y = x.copy()
                    y[u] += 1
                    y[v] -= 1
                    A[u, v, tuple(y), i][k] += x[v]
                if u == i:
                    A[u, v, tuple(x), v][k] -= 1
        rows = list(A.values())
        for j in range(5):
            pivot = next(r for r in rows if r[j])
            rows = [[a * pivot[j] - b * r[j] for a, b in zip(r, pivot)] for r in rows]
    return [dim, max(0, len(entries) - 1), 0]


def subtraction(j):
    # Integrate the divergent lower face by the incomplete beta substitution.
    B = sum(
        F((-1) ** k * comb(j, k), 2 ** (5 + k)) / F(11 + 2 * k, 2) for k in range(j + 1)
    )
    # Independent incomplete beta recurrence by parts.
    acc = F(1, 176)
    for i in range(1, j + 1):
        acc = (i * acc + F(1, 2 ** (5 + i))) / F(11 + 2 * i, 2)
    assert B == acc > 0
    return str(B * prod(range(1, 2 * j + 2, 2)) * 2**j / F(9 - 2 * j, 2))


if __name__ == "__main__":
    squares()
    ranks = [linear(d) for d in range(4)]
    even = [384 * comb(10 + d, 10) - ranks[d][0] - ranks[d + 1][1] for d in range(3)]
    check = [vacuum(d) for d in range(12)]
    assert even == [check[d][0] + (d == 0) for d in range(3)]
    print(
        json.dumps(
            dict(
                derivative_ranks_even_odd=ranks,
                even_linear_classes=even,
                one_form_before_after_diagonals_after_shears=check,
                cycle_coefficients=[subtraction(j) for j in range(5)],
            ),
            indent=2,
        )
    )

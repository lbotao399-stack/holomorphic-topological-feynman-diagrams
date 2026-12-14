"""Integer checks of sheared powers via all oriented spanning trees."""

import json
from functools import cache
from itertools import product, permutations
from math import prod, comb, lcm
from fractions import Fraction
from flint import fmpz_mat as Mat


def trees(n):
    for code in product(range(n), repeat=n - 2):
        unused = set(range(n))
        arcs = []
        for j, v in enumerate(code):
            u = min(unused.difference(code[j:]))
            unused.remove(u)
            arcs.append((u, v))
        yield tuple(arcs + [tuple(sorted(unused))])


def interpolation(d, m):
    # Lagrange weights of t^(2m) on the even polynomials through degree 2d.
    ns = tuple(j * j for j in range(d + 1))
    coeff = []
    for a in ns:
        p = [1] + [0] * m
        den = 1
        for b in ns:
            if a != b:
                p = [-b * v + (p[j - 1] if j else 0) for j, v in enumerate(p)]
                den *= a - b
        coeff.append(Fraction(p[m], den))
    q = lcm(*(x.denominator for x in coeff))
    return [int(q * x) for x in coeff], q


@cache
def matches(word):
    if not word:
        return ((),)
    out = []
    for i in range(1, len(word), 2):
        if word[i] == word[0]:
            continue
        for first in matches(word[1:i]):
            for last in matches(word[i + 1 :]):
                out.append((1,) + first + (-1,) + last)
    return tuple(out)


def powers(r, k):
    # Multiplicity of the diagonal decoration at each corner, root first.
    word = ("+" * r + "-" * r) * k
    out = []
    for steps in matches(word):
        stack = [0]
        degree = [0]
        for j, step in enumerate(steps):
            if j % (2 * r) <= r:
                degree[stack[-1]] += 1
            if step == 1:
                stack.append(len(degree))
                degree.append(0)
            else:
                stack.pop()
        assert stack == [0] and min(degree) > 0 and sum(degree) == (r + 1) * k
        out.append(tuple(degree))
    assert len(out) * (r * k + 1) == comb((r + 1) * k, k)
    return out


def test(m):
    cols = range(m + 1)
    lam = [2 + i * (1 + i) for i in cols]
    b = [1 - 2 * i for i in cols]
    c = [i * i - 3 for i in cols]

    def diag(x):
        return Mat([[v if i == j else 0 for j in cols] for i, v in enumerate(x)])

    A, B, C, I = [diag(q) for q in (lam, b, c, [1] * (m + 1))]
    f = [2 + lam[i] + (b[i] + c[i] ** 2) ** 2 for i in cols]
    d = 44  # k*(4+18*r) <=88
    w, den = interpolation(d, m)
    pairs = [(r, k) for r in range(1, 5) for k in range(1, 4 // r + 1)]
    total = dict.fromkeys(pairs, Fraction(0))
    count = 0
    num = 0
    for edges in trees(m + 1):
        num += 1
        factor = Fraction((-2) ** m, den * prod(lam[i] - lam[j] for i, j in edges))
        acc = dict.fromkeys(pairs, 0)
        for orientation in product((-1, 1), repeat=m):
            s = prod(orientation)
            arcs = [
                (i, j) if e == 1 else (j, i) for e, (i, j) in zip(orientation, edges)
            ]
            for t, weight in enumerate(w):
                if not weight:
                    continue
                count += 1
                V, Z = Mat(B), Mat(C)
                for i, j in arcs:
                    Z[i, j] = V[j, i] = t
                V += Z * Z
                U = A + V * V
                Z += U * U
                F = U + 2 * I
                H = (U * V - V * U) * F
                L, R = F, I
                for r in range(1, 5):
                    L = L * H
                    R = R * Z
                    T = L * R
                    Q = T
                    for k in range(1, 4 // r + 1):
                        if k > 1:
                            Q = Q * T
                        acc[r, k] += s * weight * int(sum(Q[i, i] for i in cols))
        for pair, v in acc.items():
            total[pair] += factor * v
    assert num == (m + 1) ** (m - 1)
    values = []
    for (r, k), v in total.items():
        predicted = 0
        if r * k == m:
            predicted = 2**m * sum(
                prod(x**a for x, a in zip(p, dg))
                for p in permutations(f)
                for dg in powers(r, k)
            )
        assert v == predicted, (r, k, m, v, predicted)
        values.append([r, k, str(v)])
    return dict(
        labels=m + 1, trees=num, interpolated_samples=count, f=f, r_k_coefficient=values
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                matching_counts=[
                    [r, k, len(powers(r, k))]
                    for r in range(1, 11)
                    for k in range(1, 10 // r + 1)
                ],
                raw=[test(m) for m in range(1, 5)],
            ),
            indent=2,
        )
    )

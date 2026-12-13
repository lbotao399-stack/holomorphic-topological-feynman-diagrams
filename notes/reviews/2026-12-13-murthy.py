"""Independent mixed-letter contour versus symmetric-group arithmetic."""

from collections import Counter
from functools import cache
from itertools import permutations, product
from math import comb, factorial, prod
from fractions import Fraction
import json

# f=2x^2 - x^3, v=x-x^2, vbar=2x+x^3
f = {2: 2, 3: -1}
v = {1: 1, 2: -1}
vbar = {1: 2, 3: 1}


@cache
def partitions(n, ceiling):
    if n == 0:
        return ((),)
    return tuple(
        (s,) + p for s in range(1, min(n, ceiling) + 1) for p in partitions(n - s, s)
    )


def z(p):
    return prod(i**m * factorial(m) for i, m in Counter(p).items())


@cache
def char(shape, cycles):
    # Coefficient of x^(lambda+rho) in the Vandermonde times the product of power sums.
    if not cycles:
        return int(not any(shape))
    k = cycles[0]
    n = len(shape)
    total = 0
    for i in range(n):
        exps = [shape[j] + n - 1 - j - k * (i == j) for j in range(n)]
        if min(exps) < 0 or len(set(exps)) < n:
            continue
        parity = sum(exps[j] > exps[i] for j in range(i + 1, n))
        sub = tuple(a - n + 1 + j for j, a in enumerate(sorted(exps, reverse=True)))
        total += (-1) ** parity * char(tuple(x for x in sub if x), cycles[1:])
    return total


def mul(A, B, L):
    out = Counter()
    for a, v1 in A.items():
        for b, v2 in B.items():
            if a + b <= L:
                out[a + b] += v1 * v2
    return {k: v for k, v in out.items() if v}


def slot_partition(p, poly, L):
    out = {0: 1}
    for a in p:
        out = mul(out, {a * b: c for b, c in poly.items()}, L)
    return out


def weighted(N, k, L):
    # Both external label spaces have length d. Simultaneously permute the
    # paired slots, independently permute each set of one-sided slots.
    total = Counter()
    for d in range(L // 2 + 1):
        weights = []
        for shape in partitions(d, d):
            D = sum(r > i - N for i, r in enumerate(shape) if i >= N)
            if D >= k:
                weights.append((shape, (-1) ** k * comb(D, k)))
        if not weights:
            continue
        for a in range(d + 1):
            for rho, alpha, beta in product(
                partitions(a, a), partitions(d - a, d - a), partitions(d - a, d - a)
            ):
                left = tuple(sorted(rho + alpha, reverse=True))
                right = tuple(sorted(rho + beta, reverse=True))
                trace = sum(
                    w * char(shape, left) * char(shape, right) for shape, w in weights
                )
                if not trace:
                    continue
                pol = mul(slot_partition(rho, f, L), slot_partition(alpha, v, L), L)
                pol = mul(pol, slot_partition(beta, vbar, L), L)
                for i, c in pol.items():
                    total[i] += Fraction(trace * c, z(rho) * z(alpha) * z(beta))
    assert all(int(val) == val for val in total.values())
    return [int(total[i]) for i in range(L + 1)]


def dual_inputs(L):
    p = {0: 1}
    for i in range(1, L + 1):
        p[i] = sum(p.get(i - a, 0) * b for a, b in f.items())
    return (
        {i: -a for i, a in p.items() if a and i},
        mul(p, vbar, L),
        mul(p, {k: -t for k, t in v.items()}, L),
    )


def plethystic(k, L, extra):
    zero = (0,) * (2 * k)
    c = Counter()
    assert k > 0
    a, b, d = dual_inputs(L)
    chars = [
        ((-1) ** (i >= k), tuple(int(j == i) for j in range(2 * k)))
        for i in range(2 * k)
    ]
    for s, p in chars:
        for n, x in b.items():
            c[n, p] += s * x
        for n, x in d.items():
            c[n, tuple(-j for j in p)] += s * x
        for t, q in chars:
            for n, x in a.items():
                c[n, tuple(r - l for r, l in zip(p, q))] += s * t * x

    def cost(key):
        n, p = key
        return n + sum(p[:k]) - sum(p[k:])

    out = {(0, zero): 1}
    for key in sorted(c, key=cost, reverse=True):
        n, p = key
        if not c[key] or cost(key) > extra:
            continue
        assert cost(key) >= 0
        new = Counter()
        for (j, r), h in out.items():
            cap = (L - j) // n
            if cost(key):
                cap = min(cap, (extra - cost((j, r))) // cost(key))
            if c[key] < 0:
                cap = min(cap, -c[key])
            for z1 in range(cap + 1):
                factor = (
                    comb(c[key] + z1 - 1, z1)
                    if c[key] > 0
                    else (-1) ** z1 * comb(-c[key], z1)
                )
                new[j + n * z1, tuple(r1 + z1 * p1 for r1, p1 in zip(r, p))] += (
                    factor * h
                )
        out = {a: y for a, y in new.items() if y}
    return out


def vacuum(L):
    # Z_infinity = product(1-f_r)^(-1) times PE[v vbar/(1-f)].
    p = {0: 1}
    for r in range(1, L // 2 + 1):
        block = {0: 1}
        for j in range(1, L // r + 1):
            block[j * r] = sum(block.get((j - l) * r, 0) * a for l, a in f.items())
        p = mul(p, block, L)
    for m, a in mul(v, dual_inputs(L)[1], L).items():
        p = mul(
            p,
            {
                m * r: comb(a + r - 1, r) if a > 0 else (-1) ** r * comb(-a, r)
                for r in range(L // m + 1)
            },
            L,
        )
    return p


def sign(seq):
    return (-1) ** sum(j < i for n, i in enumerate(seq) for j in seq[n + 1 :])


def contour(N, k, L):
    extra = L - 2 * k * (N + k)
    assert 0 <= extra <= 3
    # Expand det(1/(1-mu/nu)) by strictly increasing exponent sets.
    # Only {0,...,k-1} and its first upward shift can contribute.
    base = tuple(range(k))
    raises = [base, base[:-1] + (k,)]
    D = Counter()
    for seq in raises:
        for a, b in product(permutations(seq), repeat=2):
            D[a + tuple(-r for r in b)] += sign(a) * sign(b)
    kernel = Counter()
    for (e, z1), (u, z2) in product(D.items(), repeat=2):
        if sum(e[:k]) + sum(u[:k]) > k * (k - 1) + extra // 2:
            continue
        t = tuple(-e[i] - u[i] - (N + 1 if i < k else -N - 1) for i in range(2 * k))
        kernel[t] += z1 * z2 * (-1) ** k
    corr = Counter()
    for (m, e), h in plethystic(k, L, extra).items():
        corr[m] += Fraction(h * kernel[e], factorial(k) ** 2)
    assert all(int(t) == t for t in corr.values())
    return {m: int(t) for m, t in corr.items() if t}


def result():
    rows = []
    for N, k in ((0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (2, 1), (2, 2), (3, 1)):
        first = 2 * k * (N + k)
        L = first + 3
        c = contour(N, k, L)
        out = mul(vacuum(L), c, L)
        checked = weighted(N, k, L)
        assert [out.get(n, 0) for n in range(L + 1)] == checked
        rows.append(
            dict(
                N=N,
                k=k,
                first=first,
                through=L,
                giant=[c.get(n, 0) for n in range(first, L + 1)],
                weighted=checked[first:],
            )
        )
    return rows


if __name__ == "__main__":
    print(json.dumps(result(), sort_keys=True, indent=2))

"""Exact small certificates for the jet and reverse-Ward tests, Python 3."""
from itertools import product, combinations
from math import comb
from fractions import Fraction


def rank(columns):
    basis = {}
    for v in columns:
        v = {k: Fraction(a) for k, a in v.items() if a}
        while v:
            i = min(v)
            c = v[i]
            if i not in basis:
                basis[i] = {k: a / c for k, a in v.items()}
                break
            for k, a in basis[i].items():
                v[k] = v.get(k, 0) - c * a
                if not v[k]:
                    del v[k]
    return len(basis)


def sign(indices):
    if len(set(indices)) != len(indices):
        return 0
    return (-1)**sum(a > b for i, a in enumerate(indices) for b in indices[i+1:])


def reverse(m):
    # Column for p_i wedge e^x wedge alpha_i, other polarizations fixed.
    for i in range(m):
        for inputs in product(*[[j for j in range(5) if j != a] for a in range(m)]):
            yield {(inputs[:i]+(y,)+inputs[i+1:], tuple(sorted((i, inputs[i], y)))):
                   sign((i, inputs[i], y)) for y in range(5)}


for m in [1, 2, 3, 4]:
    r = rank(reverse(m))
    print("reverse", m, "columns", m*4**m, "rank", r)
    assert r == (4, 32, 192, 1022)[m-1]


E = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))


def pencil(p, v):
    return {(a, i, j): p[a]*(p[i]*v[j]-p[j]*v[i])
            for a in range(5) for i, j in combinations(range(5), 2)}


def quadratic(p, u):
    return {(a, b, j): p[a]*p[b]*u[j] for a in range(5) for b in range(a, 5)
            for j in range(5)}


def waves():
    for p in product((-1, 0, 1), repeat=5):
        if 1 not in p:
            continue
        a = p.index(1)
        for i in range(5):
            if a != i:
                yield p, tuple(x-p[i]*y for x, y in zip(E[i], E[a]))


f1 = rank(pencil(p, v) for p in product(range(2), repeat=5)
          if 1 <= sum(p) <= 2 for v in E)
x2 = rank(quadratic(p, u) for p, u in waves())
print("pencil span", f1, "transverse quadratic span", x2)
assert f1 == 5*10-comb(5, 3)
assert x2 == 5*15-5


# f = e^0 wedge e^1 + e^2 wedge e^3, with kernel e_4.
# The derivative of contraction on a quadratic contributes a common 2.
def contraction(u):
    return (-u[1], u[0], -u[3], u[2], 0)


r = rank(pencil(p, contraction(u)) for p, u in waves())
assert r == 40
print("rank-four constant form X2 -> F1", r, "kernel", 70-r)

m, weight, w = 12, 35, 5
excess = (weight - 2*(m-w) - w)//2
assert excess == 8 and weight == 2*(m-w)+w+2*excess
for a in range(1, 5):
    hard = m-4
    target = w-a
    need = {target}
    for _ in range(a-1):
        need = {i+j for i in need for j in (-1, 1) if 0 <= i+j <= hard}
    assert need <= {0, 2, 4}
    print("F1", a, "X2", 4-a, "hard forms", target, "from", sorted(need))
for n in (3, 2, 1):
    bounds = {a+2*(n-a)+3*(w-a)+4*(m-w-n+a) for a in range(1, n+1)}
    assert bounds == {43-2*n} and min(bounds) > weight
    print("minimum with", n, "frozen, rest raised", min(bounds))
for w in (1, 3, 5):
    hard_degree = (weight+2*m+w)//2 - 8
    extra = hard_degree - 16
    print("total forms", w, "eight hard degree", hard_degree, "extra", extra)
    assert extra == (11+w)//2

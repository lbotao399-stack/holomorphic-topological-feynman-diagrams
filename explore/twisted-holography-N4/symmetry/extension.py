"""Direct exterior identities for regular fields including all five odd vectors."""

import json
from itertools import product, combinations
from functools import cache
from flint import fmpq_mpoly_ctx
from math import factorial

ctx = fmpq_mpoly_ctx.get(("x", "y", "w1", "w2", "w3", "b1", "b2", "b3", "q"))
x, y, *rest = ctx.gens()
w = rest[:3]
bar = rest[3:6]
q = rest[6]
one = x**0
relation = q * sum(a * b for a, b in zip(w, bar)) - 1


def scale(k, H):
    return {i: k * v for i, v in H.items() if k * v}


def add(*terms):
    R = {}
    for F in terms:
        for i, c in F.items():
            R[i] = R.get(i, 0) + c
    return {i: v % relation for i, v in R.items() if v % relation}


@cache
def sign(i, j):
    return (-1) ** sum((j % 2**k).bit_count() for k in range(10) if i >> k & 1)


def mul(*terms):
    R = {0: one}
    for F in terms:
        Y = {}
        for i, c in R.items():
            for j, g in F.items():
                if not i & j:
                    Y[i | j] = Y.get(i | j, 0) + sign(i, j) * c * g
        R = Y
    return add(R)


def coord(i):
    return {2**i: one}


def cut(H, k):
    return {i ^ 2**k: sign(2**k, i) * v for i, v in H.items() if i >> k & 1}


def diff(H, i):
    def d(p):
        r = p.derivative(i)
        if 2 <= i < 8:
            r -= p.derivative(8) * q * q * rest[(i + 1) % 6]
        return r

    return add({k: d(v) for k, v in H.items()})


def delta(H):
    return add(*(diff(cut(H, i), i) for i in range(5)))


def dol(H):
    return add(*(mul(coord(i), diff(H, i)) for i in range(5, 8)))


def column(A):
    return {i: v for i, v in A.items() if not i & 3}


def bracket(A, B):
    return scale(-1, delta(mul(A, B)))


P = mul(coord(0), coord(1))
vol = mul(*[coord(i) for i in range(5, 8)])
radial = add(*(scale(bar[i], cut(vol, i + 5)) for i in range(3)))
U = scale(-2 * q**3, radial)
F = mul(P, U)
a = [scale(q * q, cut(radial, i + 5)) for i in range(3)]
b = [[scale(q, cut(cut(radial, i + 5), j + 5)) for j in range(3)] for i in range(3)]


def primitives():
    for i in range(3):
        assert dol(a[i]) == add(scale(w[i], U))
        for j in range(3):
            assert dol(b[i][j]) == add(scale(w[i], a[j]), scale(-w[j], a[i]))
            assert not add(scale(2, mul(a[i], a[j])), mul(U, b[i][j]))
            if i != j:
                sign = 1 if (i - j) % 3 == 2 else -1
                assert not add(
                    scale(3, mul(U, b[i][j])), scale(sign, diff(U, 5 - i - j))
                )


def gradients(A, m):
    C = column(A)
    return [scale(one / m, diff(C, i)) for i in range(2, 5)]


def lift(X):
    return mul(P, add(*(mul(h, j) for h, j in zip(a, X))))


def H(X, Y):
    return add(*(mul(b[i][j], X[i], Y[j]) for i, j in product(range(3), repeat=2)))


def check_one(A, m):
    assert not delta(A)
    X = gradients(A, m)
    L = lift(X)
    assert dol(L) == mul(F, A)
    R = delta(L)
    assert dol(R) == bracket(F, A)
    assert not delta(R) and not mul(F, R)
    return X, L, R


def check_pair(A, B, m, n, vanish=False):
    X, L, R = check_one(A, m)
    Y, T, S = check_one(B, n)
    C = delta(mul(A, B))
    _, LC, _ = check_one(C, m + n - 1)
    T = add(mul(R, B), mul(A, S), scale(-1, LC), scale(-1, delta(mul(L, column(B)))))
    assert not dol(T)
    Z = add(
        mul(coord(0), H(X, [diff(v, 1) for v in Y])),
        scale(-1, mul(coord(1), H(X, [diff(v, 0) for v in Y]))),
    )
    assert dol(Z) == {i: t for i, t in T.items() if i & 3 != 3}
    out = scale(-1, delta(add(mul(R, S), mul(F, delta(Z)))))
    # Independent signed formula (6), before the angular reduction.
    terms = []
    for i, j in product(range(3), repeat=2):
        if i == j:
            continue
        sign = 1 if (i - j) % 3 == 2 else -1
        terms.append(
            scale(
                sign,
                mul(
                    P,
                    diff(U, 5 - i - j),
                    add(
                        mul(diff(X[i], 0), diff(Y[j], 1)),
                        scale(-1, mul(diff(X[i], 1), diff(Y[j], 0))),
                    ),
                ),
            )
        )
    assert add(scale(2, out)) == delta(add(*terms))
    if vanish:
        assert not out
    return bool(out)


def projective():
    # Entire tangent-dependent part surviving (1). Odd generators
    # are evenized on the left by two distinct parameters.
    E = add(
        scale(x, coord(0)),
        scale(y, coord(1)),
        *(scale(-v, coord(i + 2)) for i, v in enumerate(w)),
    )

    def fields(slot):
        return [scale(z, mul(coord(slot), E)) for z in [x, y]] + [
            {0: z * v} for v in w for z in [x, y]
        ]

    for A, B in product(fields(8), fields(9)):
        check_pair(A, B, 1, 1, True)
    return 64


def trials():
    # Degree-one symbols with up to two odd generators, tangent dependence,
    # and shifts including representatives from all three normal planes.
    def suite(slot):
        for i in range(3):
            j = (i + 1) % 3
            k = (i + 2) % 3
            yield {0: w[i] * x * x}, 1
            yield {0: w[i] * y}, 1
            yield scale(x + y, mul(coord(slot), scale(w[i], coord(j + 2)))), 1
            yield scale(x * y * w[i], mul(coord(j + 2), coord(k + 2))), 1
            yield scale(
                x * x + y * y, mul(scale(w[i] * w[j], coord(k + 2)), coord(slot))
            ), 2
            yield {0: w[i] ** 3 * (x + y)}, 3
            # Mixed tangent and normal terms arising from a potential.
            yield delta(
                scale(y * x * w[i], mul(coord(slot), coord(i + 2), coord(1)))
            ), 1
            yield delta(
                scale(y * x * w[i] * w[j], mul(coord(slot), coord(i + 2), coord(1)))
            ), 2

    counts = {}
    for (A, m), (B, n) in product(suite(8), suite(9)):
        key = f"{m},{n}"
        if key not in counts:
            counts[key] = [0, 0]
        row = counts[key]
        row[0] += 1
        row[1] += int(check_pair(A, B, m, n))
    return counts


if __name__ == "__main__":
    primitives()
    print(
        json.dumps(dict(projective=projective(), before_reduction=trials()), indent=2)
    )

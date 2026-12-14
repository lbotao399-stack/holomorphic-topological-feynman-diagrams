"""Raw matrix-pairing, momentum and Laurent label checks in characteristic zero."""

import itertools
import json
from functools import cache
from flint import fmpz_mpoly_ctx

ctx = fmpz_mpoly_ctx.get(("x1", "x2", "y1", "y2", "y3"))
x, z, *y = ctx.gens()
one = x**0


# Odd bits 0...2 theta, 3..4 dx, 5..8 independent ghost and three fermions.
def plus(*args):
    out = {}
    for a in args:
        for i, v in a.items():
            out[i] = out.get(i, 0) + v
    return {i: v for i, v in out.items() if v}


@cache
def sign(i, j):
    return (-1) ** sum((j % (1 << k)).bit_count() for k in range(10) if i >> k & 1)


def times(*args):
    a = {0: one}
    for b in args:
        r = {}
        for i, v in a.items():
            for j, w in b.items():
                if i & j:
                    continue
                r[i | j] = r.get(i | j, 0) + sign(i, j) * v * w
        a = r
    return {i: v for i, v in a.items() if v}


def scale(k, a):
    return {i: k * v for i, v in a.items() if k * v}


def odd(i):
    return {1 << i: one}


def cut(i, a):
    return {j ^ (1 << i): sign(1 << i, j) * v for j, v in a.items() if j >> i & 1}


def diff(i, a):
    return {j: d for j, v in a.items() if (d := v.derivative(i))}


def d(a):
    return plus(
        *(scale(y[i], cut(i, a)) for i in range(3)),
        *(times(odd(i + 3), diff(i, a)) for i in range(2)),
    )


def mat(f):
    return [[f(i, j) for j in range(2)] for i in range(2)]


def trace(a, b):
    return plus(
        *(times(a[i][j], b[j][i]) for i, j in itertools.product(range(2), repeat=2))
    )


def prod(a, b):
    return mat(lambda i, j: plus(*(times(a[i][r], b[r][j]) for r in range(2))))


def combine(a, b):
    return mat(lambda i, j: plus(a[i][j], b[i][j]))


def field(A):
    def entry(a, b):
        out = A[0][a][b]
        for i in range(3):
            out = plus(
                out,
                times(odd(i), A[i + 1][a][b]),
                scale(-1, times(odd((i + 1) % 3), odd((i + 2) % 3), A[4 + i][a][b])),
            )
        return plus(out, times(odd(0), odd(1), odd(2), A[7][a][b]))

    return mat(entry)


def charge(A, i):
    return plus(trace(A[i + 1], A[7]), trace(A[4 + (i + 2) % 3], A[4 + (i + 1) % 3]))


def variations(A, i):
    # Insert matrix units, extract left derivative, inverse pair (c',b') positive,
    # (gamma,beta) negative. Slot nine is an external odd parameter.
    def entry(k, a, b):
        l = 7 - k if k in (0, 7) else k + 3 if k < 4 else k - 3
        even = l not in (0, 4, 5, 6)
        e = {0: one} if even else odd(9)
        u = A[l][b][a]
        A[l][b][a] = plus(u, e)
        var = plus(charge(A, i), scale(-1, base))
        A[l][b][a] = u
        return scale(1 if k in (0, 7) else -1, var if even else cut(9, var))

    base = charge(A, i)
    return [mat(lambda a, b: entry(k, a, b)) for k in range(8)]


def probe(A, p, h):
    C = field(A)
    for i in range(3):
        G = trace(mat(lambda a, b: cut(i, C[a][b])), mat(lambda a, b: cut(i, C[a][b])))
        assert cut((i + 2) % 3, cut((i + 1) % 3, G)) == scale(2, charge(A, i))
        B = variations(A, i)
        V = field(
            [
                mat(
                    lambda a, b: scale((-1 if j in (1, 2, 3, 7) else 1) * h, B[j][a][b])
                )
                for j in range(8)
            ]
        )
        for a, b in itertools.product(range(2), repeat=2):
            assert V[a][b] == scale(h, cut(i, C[a][b]))
        M = mat(lambda a, b: d(C[a][b]))
        R = mat(lambda a, b: scale(-1, d(V[a][b])))
        P = M
        S = R
        for k in range(2, p + 1):
            g = trace(P, M)
            dg = plus(trace(S, M), trace(P, R))
            assert not d(g)
            assert dg == scale(-1, d(scale(h, diff(i + 2, g))))
            if k == 2:
                for j in range(3):
                    assert not cut(
                        (j + 2) % 3, cut((j + 1) % 3, diff(j + 2, diff(j + 2, dg)))
                    )
            if k < p:
                S = combine(prod(S, M), prod(P, R))
                P = prod(P, M)
    return 3 * (p - 1)


def state():
    n = 0
    for p in range(2, 11):
        for a in range(p + 1):
            for b in range(p - a + 1):
                f = y[0] ** a * y[1] ** b * y[2] ** (p - a - b)
                for i in range(3):
                    j = (i + 1) % 3
                    k = (i + 2) % 3
                    Y = [0 * f] * 3
                    Y[k] = f.derivative(j + 2)
                    Y[j] = -f.derivative(k + 2)
                    assert not sum(v.derivative(2 + h) for h, v in enumerate(Y))

                    def curl(h):
                        r = (h + 1) % 3
                        s = (h + 2) % 3
                        return scale(
                            Y[h], plus(scale(y[s], odd(r)), scale(-y[r], odd(s)))
                        )

                    T = plus(*(curl(h) for h in range(3)))
                    potential = times(
                        odd(i),
                        plus(*(scale(f.derivative(r + 2), odd(r)) for r in range(3))),
                    )
                    assert T == scale(-1, d(potential))
                    # Recover the physical vector coefficients by the factorial adjoint.
                    for h in range(3):
                        r = (h + 1) % 3
                        s = (h + 2) % 3
                        assert plus(
                            cut(r, diff(s + 2, T)), scale(-1, cut(s, diff(r + 2, T)))
                        ) == scale((p + 1) * Y[h], {0: one})
                    n += 1
    return n


def main():
    def entry(k, i, j):
        r = 1 + 4 * k + 2 * i + j
        u = {0: (r * r % 13 - 6) + (r % 7 - 3) * x + (r**3 % 17 - 8) * z}
        return times(odd(5 if k == 0 else k + 2), u) if k in (0, 4, 5, 6) else u

    A = [mat(lambda i, j: entry(k, i, j)) for k in range(8)]
    count = sum(probe(A, 4, h) for h in [one, x * x, z, x * z + x])
    print(json.dumps(dict(matrix_momentum=count, chiral=state()), indent=2))


if __name__ == "__main__":
    main()

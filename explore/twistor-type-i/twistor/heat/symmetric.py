"""Exterior trace identities and principal sewn symbols for the inversion correction."""

from itertools import product, permutations
import json

I = range(3)


def sign(p):
    return (-1) ** sum(i > j for a, i in enumerate(p) for j in p[a + 1 :])


# Exterior polynomials indexed by ordered tuples of distinct variables.
def combine(*terms):
    out = {}
    for a, p in terms:
        for key, v in p.items():
            out[key] = out.get(key, 0) + a * v
    return {m: n for m, n in out.items() if n}


def mul(p, q):
    out = {}
    for m, a in p.items():
        for n, b in q.items():
            if set(m).intersection(n):
                continue
            key = tuple(sorted(m + n))
            out[key] = out.get(key, 0) + a * b * sign(m + n)
    return {m: n for m, n in out.items() if n}


def mat(f):
    return [[f(i, j) for j in I] for i in I]


def mm(p, q):
    return mat(lambda i, j: combine(*[(1, mul(p[i][k], q[k][j])) for k in I]))


def tr(m):
    return combine(*[(1, m[i][i]) for i in I])


def traces():
    # ell=(1,0,0), odd U variables 0..2, first jets 3..11.
    M = mat(lambda i, j: {(3 + 3 * i + j,): 1})
    A = mat(lambda i, j: {(i,): 1} if j == 0 else {})
    Mt = mat(lambda i, j: combine((1, M[i][j]), (-1, A[i][j]), (-int(i == j), A[0][0])))
    At = mat(lambda i, j: combine((-1, A[i][j])))
    assert tr(mm(Mt, At)) == combine((-1, tr(mm(M, A))))
    shift = combine((1, tr(mm(mm(Mt, Mt), Mt))), (-1, tr(mm(mm(M, M), M))))
    d = combine((1, tr(mm(mm(M, M), A))), (-1, tr(mm(M, mm(A, A)))))
    assert shift == combine((-3, d))
    return [len(tr(mm(M, A))), len(shift), sum(map(abs, shift.values()))]


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def det(x, y, z):
    return sum(sign(p) * x[p[0]] * y[p[1]] * z[p[2]] for p in permutations(I))


def B(a, k):
    return tuple(int(a == 0) * k[b] + int(b == 0) * k[a] for b in I)


def D(a, b, k, l):
    p = (k, l, neg(add(k, l)))
    E = []
    for c in I:
        u = (a, b, c)
        E.append(
            sum(
                sign((i, j, h)) * p[i][u[j]] * p[j][u[h]]
                for i, j, h in permutations(I)
                if u[i] == 0
            )
        )
    return tuple(E)


def sewn3(a, k):
    return [
        det(B(a[i], k[i]), D(a[j], a[h], k[j], k[h]), k[i])
        for i, j, h in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    ]


def sewn4(a, k):
    return [
        det(D(a[0], a[i], k[0], k[i]), D(a[j], a[h], k[j], k[h]), add(k[0], k[i]))
        for i, j, h in ((1, 2, 3), (2, 3, 1), (3, 1, 2))
    ]


def check(n):
    k = [(0, 1, 0), (0, 0, 1)]
    if n == 4:
        k.append((1, 0, 0))
    k.append(tuple(-sum(x) for x in zip(*k)))
    found = []
    for a in product(I, repeat=n):
        t = (sewn3 if n == 3 else sewn4)(a, k)
        if sum(t):
            found.append((a, t))
    return dict(momenta=k, nonzero=len(found), witnesses=found)


if __name__ == "__main__":
    print(json.dumps(dict(trace=traces(), JD=check(3), DD=check(4)), indent=2))

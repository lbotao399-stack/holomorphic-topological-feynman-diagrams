"""Arbitrary-point source-chain check of the first corrected representative."""

from sympy import Matrix, eye, expand, symbols
from itertools import combinations
import json

z, x, y = symbols("z x y")
point = Matrix([z, x, y])
target = Matrix([-1 / z, x / z, y / z])
J = target.jacobian(point)
N = J.inv()
U = Matrix(symbols("u:3"))
M = Matrix(3, 3, symbols("m:9"))
t = Matrix(symbols("t:3"))
h = Matrix(3, 3, lambda i, j: symbols("h%d%d" % (min(i, j), max(i, j))))
ell = Matrix([1 / z, 0, 0])
ell1 = Matrix([1 / target[0], 0, 0])
Y = J * U
T = N.T * t


def diff(q):
    return q.jacobian(point) + q.jacobian(U) * M + q.jacobian(t) * h


def wedge(a, b):
    return a * b.T - b * a.T


def disk(u, T, l):
    beta = diff(T + 2 * l).T * diff(u)
    beta -= beta.T
    a = J.T * l if l is ell1 else l
    b = J.T * T if l is ell1 else T
    correction = wedge(a, diff(T.T * u).T) - wedge(b, diff(l.T * u).T)
    return beta, 2 * beta + correction


def check(matrix):
    assert all(expand(x) == 0 for x in matrix)


check(N * J - eye(3))
check(J.T * ell1 + ell)
check(N * diff(Y) - M + ell.dot(U) * eye(3) + U * ell.T)
check(N * Y * ell1.T * J + U * ell.T)
a, b = disk(U, t, ell)
c, d = disk(Y, T, ell1)
w = wedge(t, diff(ell.T * U).T)
check(c - a - w - wedge(ell, diff(t.T * U).T))
check(d - b - 4 * w)


def tensor(i):
    return Matrix(3, 3, symbols(i + ":9")), Matrix(symbols(i + "v:3")) * ell.T


def tr(x, y, z):
    return (x * (z * y - y * z)).trace()


def sphere(args):
    even = 0
    for i in range(8):
        k = i.bit_count()
        if k == 3:
            continue
        even += [2, -1, 1][k] * tr(*(a[i >> j & 1] for j, a in enumerate(args)))
    return even


seq = [tensor(i) for i in "abc"]
pulled = [(m - v, -v) for m, v in seq]  # identity shifts drop in the trace
s = expand(sphere(seq))
assert expand(sphere(pulled) - s) == 0
assert expand(tr(*(a[1] for a in seq))) == 0


def size(m):
    return sum(
        len(expand(m[i, j]).as_ordered_terms()) for i, j in combinations(range(3), 2)
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                raw_disk=size(a),
                twice_disk=size(b),
                shift_disk=size(w),
                twice_sphere=len(s.as_ordered_terms()),
            ),
            indent=2,
        )
    )

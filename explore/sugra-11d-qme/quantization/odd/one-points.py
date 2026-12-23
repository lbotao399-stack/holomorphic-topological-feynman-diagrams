"""A singular transverse ternary cubic with eight reduced projective critical points."""

from itertools import permutations, product
from sympy import Matrix, symbols

z, u, v, w = symbols("z u v w")
y = (u, v, w)
Q = u * v * w + z * (u**2 + v**2 + w**2)
g = Matrix([Q.diff(t) for t in y])
J = g.jacobian((z,) + y)
points = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 0, 0, 0)]
points += [(1, a, b, c) for a, b, c in product([-2, 2], repeat=3) if a * b * c == -8]
assert len(points) == 8
for p in points:
    subs = dict(zip((z,) + y, p))
    assert not any(g.subs(subs))
    i = next(i for i, k in enumerate(p) if k != 0)
    minor = J.subs(subs)
    minor.col_del(i)
    assert minor.det() != 0
    print(p, "chart", i, "determinant", minor.det())


def sign(t):
    if len(set(t)) < 3:
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(t) for y in t[i + 1 :])


# Cubic tensor d^3(uvw). The four rows are copies, columns contract by volume.
I = 0
for rows in product(permutations(range(3)), repeat=4):
    s = 1
    for j in range(4):
        col = tuple(rows[i][j - (j > i)] for i in range(4) if i != j)
        s *= sign(col)
    I += s
assert I
print("quartic invariant", I)

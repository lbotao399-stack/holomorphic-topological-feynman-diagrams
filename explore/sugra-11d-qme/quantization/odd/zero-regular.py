"""First derivatives at a double eigenvalue, using exact determinant multilinearity."""

from itertools import combinations
from math import comb, prod

from sympy import Matrix, Rational, eye, zeros


def matrix(t, changed_entry=None, changed_vector=None):
    Q = eye(5)
    R = zeros(5)
    for i, v in enumerate([0, t, 1, 2, 3]):
        R[i, i] = v
    r = Matrix([0, t, 1, 2, 3])
    s = Matrix([-1] * 5)
    if changed_entry is not None:
        a, i, j = changed_entry
        M = [Q, R][a]
        M[i, j] += 1
        if i != j:
            M[j, i] += 1
    if changed_vector is not None:
        a, i = changed_vector
        [r, s][a][i] += 1
    # Multiplication by the pencil followed by the polarized colour square.
    z = zeros(5)
    left = Matrix.vstack(Q.row_join(z), R.row_join(Q), z.row_join(R))
    E = [R * r, (R * s - Q * r) / 2, -Q * s]
    tail = zeros(15, 5)
    for i in range(3):
        for j in range(3):
            tail[5 * i : 5 * i + 5, i + j] = E[j] * Rational(
                comb(2, i) * comb(2, j), comb(4, i + j)
            )
    return left.row_join(tail)


def mixed(a, i, j, k):
    h = (a, i, j)
    v = (a, k)
    base = matrix(0)
    first = matrix(0, h) - base
    second = matrix(0, None, v) - base
    both = matrix(0, h, v) - base - first - second
    out = 0
    for l in range(15):
        if any(both[:, l]):
            changed = base.copy()
            changed[:, l] = both[:, l]
            out += changed.det(method="domain-ge")
        if not any(first[:, l]):
            continue
        for m in range(15):
            if l == m or not any(second[:, m]):
                continue
            changed = base.copy()
            changed[:, l] = first[:, l]
            changed[:, m] = second[:, m]
            out += changed.det(method="domain-ge")
    return out


if __name__ == "__main__":
    v = [0, 4, 1, 2, 3]
    sign = matrix(4).det(method="domain-ge") / prod(
        v[j] - v[i] for i, j in combinations(range(5), 2)
    )
    assert sign == 1
    print("orientation", sign)
    out = []
    for i, j, k in [(0, 0, 1), (0, 1, 0), (1, 1, 1)]:
        value = sum(mixed(t, i, j, k) for t in range(2))
        print(i + 1, j + 1, k + 1, value)
        out.append(value)
    assert out == [108, -108, 0]
    print("quadratic vector", 2 * out[0] - out[1] + out[2])

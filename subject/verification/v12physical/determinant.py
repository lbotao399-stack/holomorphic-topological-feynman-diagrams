"""Ghost-one inverse Dolbeault determinant from exterior multiplication and contraction."""

from fractions import Fraction as Q
from itertools import permutations
from math import factorial

from flint import fmpz_mat as Matrix


def as_real(rows):
    # A Gaussian integer matrix on real and imaginary parts.
    x = [[p[0] for p in row] for row in rows]
    y = [[p[1] for p in row] for row in rows]
    return Matrix(
        [r + [-a for a in s] for r, s in zip(x, y)] + [s + r for r, s in zip(x, y)]
    )


def exterior(vector, contract):
    n = 1 << len(vector)
    a = Matrix(2 * n, 2 * n)
    for m in range(n):
        for k, (x, y) in enumerate(vector):
            bit = 1 << k
            if bool(m & bit) != contract:
                continue
            sign = (-1) ** (m & (bit - 1)).bit_count()
            target = m ^ bit
            a[target, m] = a[target + n, m + n] = sign * x
            a[target + n, m] = sign * y
            a[target, m + n] = -sign * y
    return a


def centered(rows, weights):
    h = len(rows)
    shift = [[0, 0] * h]
    for row in rows:
        shift.append(
            [a + b for a, b in zip(shift[-1], [z for pair in row for z in pair])]
        )
    scale = sum(weights)
    average = [sum(x * w for x, w in zip(col, weights)) for col in zip(*shift)]
    momenta = []
    for row in shift:
        p = [x - scale * y for x, y in zip(average, row)]
        momenta.append(list(zip(p[::2], p[1::2])))
    assert all(
        sum(weights[j] * momenta[j][k][d] for j in range(h + 1)) == 0
        for k in range(h)
        for d in range(2)
    )
    return momenta


def supertrace(a, dim):
    n = 1 << dim
    return tuple(
        sum((-1) ** i.bit_count() * int(a[i + offset, i]) for i in range(n))
        for offset in (0, n)
    )


def verify(rows, weights, normal):
    h = len(rows)
    p = centered(rows, weights)
    q = [
        [(x - u, y - v) for (x, y), (u, v) in zip(t, s)]
        for t, s in zip(p, p[1:] + p[:1])
    ]
    value = normal_value = None
    for u, v in zip(p, q):
        bar = [(x, -y) for x, y in v]
        a = exterior(u, True) * exterior(bar, False)
        value = a if value is None else value * a
        if normal:
            # An arbitrary nonzero normal contraction lowers normal degree.
            b = exterior(u + [(2, -1)], True) * exterior(bar + [(0, 0)], False)
            n = 1 << h
            for i in range(4 * n):
                if i & n:
                    for j in range(4 * n):
                        b[i, j] *= 2
            normal_value = b if normal_value is None else normal_value * b
    phase = sum(w * sum(x * x + y * y for x, y in u) for w, u in zip(weights, p))
    phase = Q(phase, sum(weights))
    predicted = int(as_real(q[:-1]).det()) * phase
    assert predicted > 0
    assert supertrace(value, h) == (predicted, 0)
    if normal:
        # Test the two diagonal blocks with distinct multipliers 1 and 2.
        assert supertrace(normal_value, h + 1) == ((1 - 2 ** (h + 1)) * predicted, 0)


def main():
    checks = normal_checks = 0
    for h in range(1, 6):
        for offset in [0, 1]:
            rows = [
                [
                    (
                        int(j == k) + int(j + 1 == k),
                        offset * (1 + j - 2 * k + int(j == k)),
                    )
                    for k in range(h)
                ]
                for j in range(h)
            ]
            w = [1 + (index + offset) ** 2 for index in range(h + 1)]
            for index, ordered in enumerate(permutations(rows)):
                verify(ordered, w, index == 0)
                checks += 1
                normal_checks += int(index == 0)
        # Strip powers of pi. The inverse determinant contributes (-1)^m.
        # Each interior gives -2i, the ghost contributes i/2.
        m = h + 1
        ratio = Q((-1) ** m * (-2) ** m * (-1) ** (h + 1) * 2**h, 2 * 4**h)
        assert ratio == (-1) ** (h + 1)
        print("H", h, "ghost-one per (2 pi i)^(-H)", ratio / factorial(h))
    print(
        "Dolbeault supertraces",
        checks,
        "including product complex tests",
        normal_checks,
    )


if __name__ == "__main__":
    main()

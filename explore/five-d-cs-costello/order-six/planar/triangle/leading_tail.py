"""Check the large matching-edge limit on nested triangular disks."""

from fractions import Fraction as F
from hashlib import sha256
from math import factorial
import json
from flint import fmpq_mat, fmpq


def matrix(rows):
    return fmpq_mat(
        [[fmpq(F(v).numerator, F(v).denominator) for v in row] for row in rows]
    )


def system(h, epsilon, shifts, step=None):
    # The variable of edge (3,4) is its length divided by q.
    # Use epsilon=1/q including the limit value zero.
    positions = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
    cols = []
    shares = {}
    offsets = {i: F(1 + (i % 3) * shifts) for i in range(3, h + 3)}
    third = 2
    for i in range(3, h + 3, 2):
        cols.extend(
            [(i, i + 1), (i, 0), (i, 1), (i, third), (i + 1, 0), (i + 1, third)]
        )
        u = tuple(
            (a + b + c) / 3
            for a, b, c in zip(positions[0], positions[1], positions[third])
        )
        w = tuple(a + c - 2 * d for a, c, d in zip(positions[0], positions[third], u))
        if i == 3:
            z = w
            v = tuple(a + epsilon * t for a, t in zip(u, z))
            # Scaled deficits q(1-p).
            shares[i] = 12 + offsets[i]
            shares[i + 1] = 2 + offsets[i + 1]
        else:
            v = tuple(a + t / 3 for a, t in zip(u, w))
            unit = F(16) ** (-(i - 3) // 2)
            shares[i] = unit / (13 * unit + offsets[i])
            shares[i + 1] = unit / (3 * unit + offsets[i + 1])
        positions.extend([u, v])
        third = i

    # A unit coordinate perturbation at the limiting configuration.
    data = [
        c for i, point in enumerate(positions[3:], 3) for c in (z if i == 4 else point)
    ] + list(shares.values())
    if step is not None:
        assert not epsilon
        data[step] += 1
        for k in range(h):
            if k == 1:
                z = data[2:4]
                positions[4] = positions[3]
            else:
                positions[k + 3] = data[2 * k : 2 * k + 2]
            shares[k + 3] = data[2 * h + k]
    rows = []
    right = []
    for i in range(3, 3 + h):
        for d in range(2):
            row = []
            for k, (a, b) in enumerate(cols):
                if i not in (a, b):
                    row.append(0)
                elif k == 0:
                    row.append(-z[d] if i == 3 else z[d])
                else:
                    row.append(positions[i][d] - positions[a + b - i][d])
            rows.append(row)
            right.append([0])
        x = shares[i]
        if i < 5:
            row = [
                x if k == 0 else -(1 - x * epsilon) * int(i in edge)
                for k, edge in enumerate(cols)
            ]
            right.append([(1 - x * epsilon) * offsets[i]])
        else:
            row = [
                int(k % 6 == 0 and i in edge) - x * int(i in edge)
                for k, edge in enumerate(cols)
            ]
            right.append([x * offsets[i]])
        rows.append(row)
    return matrix(rows), matrix(right), data


def solve(h, epsilon, shifts):
    A, B, _ = system(h, epsilon, shifts)
    det = A.det()
    assert det
    lengths = A.solve(B)
    assert A * lengths == B
    found = [lengths[k, 0] for k in range(3 * h)]
    assert min(found) > 0
    if epsilon == 0:
        assert found[0] == found[4] == found[5] == 1
    return (det > 0), min(found), str(det) + " " + str(found)


def box(h):
    A, B, data = system(h, F(0), 0)
    inv = A.inv()
    L = inv * B
    n = 3 * h
    radii = []
    for k, value in enumerate(data):
        a, b, _ = system(h, F(0), 0, k)
        G = inv * (a - A)
        residual = inv * (b - B) - G * L
        cost = max(
            (abs(residual[i, 0]) + sum(abs(G[i, j]) * L[j, 0] for j in range(n)))
            / L[i, 0]
            for i in range(n)
        )
        radius = min(F(1, 2), F(1, 2 * n) / F(str(cost))) if cost else F(1, 2)
        if k < 2 * h and k // 2 != 1:
            i = 2 * (k // 2)
            radius = min(radius, value / 2, (1 - data[i] - data[i + 1]) / 4)
        if k > 2 * h + 1:
            radius = min(radius, value / 2, (1 - value) / 2)
        assert radius > 0
        radii.append(radius)
    volume = F(1)
    for radius in radii:
        volume *= 2 * radius
    bound = volume / (5 * 3**9 * 2 ** (h // 2 + 1))
    return dict(
        interior=h, radii=list(map(str, radii)), volume=str(volume), lower=str(bound)
    )


def run(h):
    digest = sha256()
    minima = []
    for s in (0, 1, 3):
        for j, r in enumerate([0, 127, 255, 1023, 65535, 2**31 - 1]):
            orientation, small, data = solve(h, F(1, r) if r else F(0), s)
            if j == 0:
                limit = orientation
            assert orientation == limit
            minima.append(small)
            digest.update((data + "\n").encode("ascii"))
    return dict(
        interior=h,
        systems=len(minima),
        minimum=str(min(minima)),
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    two = factorial(3) * F(factorial(2) ** 2, factorial(5))
    assert two == F(1, 5)
    print(
        json.dumps(
            dict(
                pair_coefficient=str(two * 4 * 2 / 5),
                nested=[run(h) for h in range(2, 18, 2)],
                boxes=[box(h) for h in (2, 4, 6, 8)],
            ),
            indent=2,
        )
    )

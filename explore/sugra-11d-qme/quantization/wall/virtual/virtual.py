"""Virtual metric tests and the first one-bracket obstruction in SO(16)."""

from functools import cache
from itertools import product

import numpy as np

p = 1009
cases = 30
degrees = np.array([4, 4, 4, 2, 2, 1, 1], dtype=np.int64)
pairs = np.array([0, 0, 1, 1, 2, 2, 3, 4], dtype=np.int64)


# Every matrix has the form Y J on the left 2-by-2 block and t Y J
# on the others. Keep those powers outside the arrays for the moment.
def coefficient(letter, row, i, j):
    mask = (1 << 64) - 1
    value = 1019 + (row + 11) * 1010101 + letter * 13231
    value += 1024 * min(i, j) + max(i, j)
    value = ((value ^ (value >> 29)) * 0xBF58476D1CE4E5B9) & mask
    value = ((value ^ (value >> 31)) * 0x94D049BB133111EB) & mask
    return (value ^ (value >> 29)) % p


Y = np.empty((8, cases, 6, 6), dtype=np.int64)
for j, label in enumerate([0, 1, 2, 3, 4, 10, 11, 9]):
    for row, i, k in product(range(cases), range(6), range(6)):
        Y[j, row, i, k] = coefficient(label, row, i, k)
A = (Y[..., [1, 0, 3, 2, 5, 4]] * [-1, 1, -1, 1, -1, 1]) % p


def append(matrix, i):
    """Append the ith letter on the right, with its column powers."""
    new = matrix @ A[i, :, None]
    new[:, 1:, :, 2:] = new[:, :-1, :, 2:]
    new[:, 0, :, 2:] = 0
    return new


def symmetrize():
    """Truncate at t squared and alternate the last two letter types."""
    matrices = {}
    sizes = list(product(*(range(int(k) + 1) for k in degrees)))
    for row in sizes:
        weight = sum(row)
        entry = np.zeros((cases, 3, 6, 6), dtype=np.int64)
        if weight:
            for j, count in enumerate(row):
                if not count:
                    continue
                less = row[:j] + (count - 1,) + row[j + 1 :]
                signed = -count if j == 5 and row[6] else count
                entry += signed * append(matrices[less], j)
            entry = (entry * pow(weight, -1, p)) % p
        else:
            entry[:, 0] = np.eye(6, dtype=np.int64)
        matrices[row] = entry
    return matrices


def moments():
    matrices = symmetrize()
    block = {}
    for mask in range(1, 512):
        labels = pairs[[bool(mask >> j & 1) for j in range(8)]]
        counts = tuple(2 * np.bincount(labels, minlength=5))
        if mask & 256:
            marked = matrices[counts + (1, 1)]
            matrix = append(marked, 7) * (2 * mask.bit_count())
        else:
            matrix = matrices[counts + (0, 0)]
        block[mask] = np.trace(matrix, axis1=-2, axis2=-1) % p
    return block


def test_matrix():
    block = moments()

    @cache
    def partitions(mask):
        if not mask:
            unit = np.zeros((cases, 3), dtype=np.int64)
            unit[:, 0] = 1
            return {(): unit}
        result = {}
        sub = mask
        while sub:
            if sub & -mask:
                left = block[sub]
                for shape, right in partitions(mask ^ sub).items():
                    key = tuple(sorted((sub.bit_count(),) + shape))
                    if key not in result:
                        result[key] = np.zeros((cases, 3), dtype=np.int64)
                    for j in range(3):
                        result[key][:, j:] += left[:, j, None] * right[:, : 3 - j]
            sub = (sub - 1) & mask
        return {shape: row % p for shape, row in result.items()}

    values = partitions(511)
    keys = sorted(values, key=lambda k: tuple(reversed(k)))
    assert len(keys) == cases
    return np.stack([values[key][:, 2] for key in keys], axis=1)


def determinant(matrix):
    value = 1
    for i in range(len(matrix)):
        j = next(r for r in range(i, len(matrix)) if matrix[r, i])
        if i != j:
            value = -value
            matrix[[i, j]] = matrix[[j, i]]
        pivot = int(matrix[i, i])
        value = value * pivot % p
        matrix[i] = matrix[i] * pow(pivot, -1, p) % p
        matrix[i + 1 :] -= matrix[i + 1 :, i, None] * matrix[i]
        matrix[i + 1 :] %= p
    return value


if __name__ == "__main__":
    print("pairs   letters   minimum tail   maximum lost tail")
    for w in (9, 10, 11):
        smallest = 2 * (9 - 3)
        largest = 2 * (2 * w - 17)
        assert smallest > largest
        print(f"{w:5d} {2 * w:9d} {smallest:14d} {largest:19d}")
    print("extra brackets   minimum descendant tail   maximum lost tail")
    for j in range(4):
        minimum = 12 - j
        maximum = 2 * (18 + j - 17)
        assert minimum > maximum
        print(f"{j:14d} {minimum:25d} {maximum:19d}")
    print("one-bracket test determinant modulo", p, "=", determinant(test_matrix()))

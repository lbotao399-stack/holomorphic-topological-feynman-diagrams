"""Exact constant-two-form restrictions on ten-slot cochains.

All column pivots below are taken in a single prime field.  See README.md
for the passage from the *joint* full-rank tests to characteristic zero.
"""
from itertools import product
import json
from math import isqrt, prod

from flint import nmod_mat

PRIME = 104729
# Sixth momentum, potential in the basis dual to the transformed vectors.
CASES = [
    ((464, 574, 477, 463, 521), (602, 195, 190, 525, 488)),
    ((645, 629, 191, 97, 458), (311, 146, 93, 552, 650)),
    ((43, 610, 406, 464, 670), (631, 666, 162, 639, 16)),
]


def axes(i):
    """For the extra hyperplane take e_j-e_0, j=1,2,3,4."""
    return tuple(j for j in range(5) if j != (i % 5))


def encode(row):
    return sum(x << (3 * j) for j, x in enumerate(row))


def columns(m):
    """Map the singled-out response tensor to the ten two-form tests."""
    for i in range(m):
        for row in product(*(axes(j) for j in range(m))):
            code = encode(row)
            x = row[i]
            vector = {}
            for y in axes(i):
                if x == y:
                    continue
                # Low five bits are a bivector pair, remaining bits a wave test.
                pos = (code + ((y - x) << (3 * i))) << 5
                vector[pos + min(x, y) * 5 + max(x, y)] = 1 if x < y else -1
                if i == 5:
                    # (e_x-e_0) wedge (e_y-e_0) includes e_0 wedge (e_x-e_y).
                    vector[pos + x] = 1
                    vector[pos + y] = -1
            yield i, code, vector


def eliminate(m):
    """Track just the sixth block of the null vectors in extra rows."""
    tag = 1 << (3 * m + 5)
    pivots = {}
    kernel = []
    for i, code, vector in columns(m):
        if i == 5:
            vector[tag + code] = 1
        while vector:
            row = min(vector)
            if row >= tag:
                kernel.append({k - tag: v for k, v in vector.items()})
                break
            if row not in pivots:
                scale = pow(vector.pop(row), -1, PRIME)
                pivots[row] = {k: a * scale % PRIME for k, a in vector.items()}
                break
            multiple = vector.pop(row)
            for k, a in pivots[row].items():
                value = (vector.get(k, 0) - multiple * a) % PRIME
                if value:
                    vector[k] = value
                else:
                    vector.pop(k, None)
        else:
            raise AssertionError("a dependency before the sixth block")
    assert len(pivots) + len(kernel) == m * 4**m
    return len(pivots), kernel


def evaluate(kernel, d, a):
    """Sixth input F=d wedge diag(d)a. First five are coordinate vectors."""
    positions = {encode(row): j for j, row in
                 enumerate(product(*(axes(i) for i in range(5))))}
    values = []
    for relation in kernel:
        output = [0] * len(positions)
        for code, value in relation.items():
            j = positions[code & ((1 << 15) - 1)]
            factor = a[code >> 15] * prod(d[(code >> (3 * i)) & 7] for i in range(5))
            output[j] = (output[j] + value * factor) % PRIME
        values.append(output)
    return values


def main():
    assert all(PRIME % j for j in range(2, isqrt(PRIME) + 1))
    rows = []
    for m in (2, 4, 5, 6):
        rank, kernel = eliminate(m)
        assert len(kernel) == (128 if m == 6 else 0)
        rows.append(dict(slots=m, columns=m * 4**m, rank=rank, nullity=len(kernel)))
    one, two, three = [evaluate(kernel, d, a) for d, a in CASES]
    zero = [0] * 4**5
    joint = nmod_mat([r + r for r in one] +
                     [r + zero for r in two] +
                     [zero + r for r in three], PRIME)
    rank = joint.rank()
    assert rank == 3 * len(kernel)
    return dict(prime=PRIME, systems=rows, sixth_inputs=CASES,
                equality_rows=joint.ncols(), equality_rank=rank,
                combined_columns=3 * 6 * 4**6, combined_rank=3 * rows[-1]['rank'] + rank)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))

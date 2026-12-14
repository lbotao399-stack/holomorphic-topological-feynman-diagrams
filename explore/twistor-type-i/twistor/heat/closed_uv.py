"""Uniform simplex integration on the four-sphere loop, all unrestricted entries."""

import itertools as it, json
from fractions import Fraction as F
from math import prod
from all_disks import integrated, mean
import sympy as s

orders = [(0,) + p for p in it.permutations((1, 2, 3))]
slots = (0, 1, 2, 3)


def closed():
    result = {}
    for indices in it.product(range(3), repeat=4):
        partial = 0
        for order in orders:
            ys = []
            for i in range(4):
                p = [int(j == indices[i]) - int(j == 3) for j in order]
                q = [sum(p[: j + 1]) for j in range(4)]
                ys.append([tuple(q[h] - q[j] for j in range(4)) for h in range(4)])
            for choose in range(16):
                subset = [i for i in range(4) if choose >> i & 1]
                col = list(range(4))
                for i, j in zip(subset, subset[1:] + subset[:1]):
                    col[i] = j
                partial += (3 if not subset else (-1) ** len(subset)) * mean(
                    4, tuple(sorted(ys[order[i]][col[i]] for i in range(4)))
                )
        result[indices] = partial / 6
    return result


def basis():
    result = {}
    for indices in it.product(range(3), repeat=4):
        parts = [0] * 5
        for sigma in it.permutations(slots):
            w = sum(i == j for i, j in enumerate(sigma))
            index = {
                4: 0,
                2: 1,
                1: 3,
                0: (2 if all(sigma[sigma[k]] == k for k in slots) else 4),
            }[w]
            parts[index] += prod(
                int(j == k) - int(j == 3) for j, k in zip(sigma, indices)
            )
        result[indices] = parts
    return result


if __name__ == "__main__":
    a = closed()
    b = basis()
    o = integrated(4, slots, orders)
    rank = s.Matrix(list(b.values())).rank()
    assert rank == 4
    rows = {}
    for k, (t0, t2, t22, t3, t4) in b.items():
        assert o[k] == F(t22, 144) + F(t4, 720)
        assert a[k] - 2 * o[k] == -F(5 * t0, 24) + F(t2, 8) - F(t3, 12)
        rows["".join(map(str, k))] = [str(a[k]), str(o[k])]
    print(json.dumps(dict(rank=rank, closed_open=rows), sort_keys=True, indent=2))

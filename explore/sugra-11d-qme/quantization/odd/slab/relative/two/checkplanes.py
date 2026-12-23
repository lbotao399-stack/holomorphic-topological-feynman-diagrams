"""Extract normal coefficients instead of choosing random planes."""

from itertools import combinations, product

from flint import nmod_mat


def table(q):
    out = []
    for free in combinations(range(8), 2):
        # coefficients in s,t with u'=1
        p = {(0, 0): [1]}
        for i, (x, y) in enumerate(q):
            if i in free:
                continue
            v = {}
            for (s, t), row in p.items():
                for power, first, second in (
                    ((s, t), -y, x),
                    ((s + 1, t), 0, -1),
                    ((s, t + 1), 1, 0),
                ):
                    vec = v.setdefault(power, [0] * 2 * len(row))
                    for k, c in enumerate(row):
                        vec[2 * k] = (vec[2 * k] + first * c) % 251
                        vec[2 * k + 1] = (vec[2 * k + 1] + second * c) % 251
            p = v
        for val in product(range(2), repeat=2):
            for row in p.values():
                z = row
                for j, b in zip(free, val):
                    stride = len(z) >> j
                    z = [
                        n
                        for i in range(0, len(z), stride)
                        for n in [0] * (b * stride)
                        + z[i : i + stride]
                        + [0] * ((1 - b) * stride)
                    ]
                out.append(z)
    return out


q = [(i, i**3) for i in range(1, 9)]
rows = table(q)
print(
    "normal coefficient rows",
    len(rows),
    len(rows[0]),
    "rank mod 251",
    nmod_mat(rows, 251).rank(),
)

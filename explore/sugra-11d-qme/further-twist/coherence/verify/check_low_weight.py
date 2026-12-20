"""Finite exterior checks for low.md."""

from itertools import combinations


def wedge(left, right):
    if set(left).intersection(right):
        return 0, ()
    sign = (-1) ** sum(i > j for i in left for j in right)
    return sign, tuple(sorted(left + right))


coordinates = tuple(range(1, 6))
pairs = tuple(combinations(coordinates, 2))


def multiplication(df_degree, spatial_degree, prime):
    pivots = {}
    columns = 0
    for labels in combinations(pairs, df_degree):
        for spatial in combinations(coordinates, spatial_degree):
            columns += 1
            column = {}
            for label in pairs:
                sign_f, new_labels = wedge((label,), labels)
                sign_z, new_spatial = wedge(label, spatial)
                if sign_f * sign_z:
                    column[new_labels, new_spatial] = sign_f * sign_z
            while column:
                key = min(column)
                if key not in pivots:
                    inverse = pow(column[key], -1, prime)
                    pivots[key] = {
                        i: value * inverse % prime for i, value in column.items()
                    }
                    break
                factor = column[key]
                for i, value in pivots[key].items():
                    updated = (column.get(i, 0) - factor * value) % prime
                    if updated:
                        column[i] = updated
                    else:
                        column.pop(i, None)
    return columns, len(pivots)


for n, l in [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2)]:
    columns, rank = multiplication(n, l, 251)
    assert (columns, rank) == multiplication(n, l, 1009)
    assert columns - rank == int((n, l) == (1, 2))
    print(f"df={n}, spatial={l}, columns={columns}, rank={rank}")

exterior = wedge((5,), (1, 2, 3, 4))[0]
cycle = wedge((2, 3, 4), (1,))[0]
assert exterior * cycle == -1
print(f"curvature test {exterior} * ({cycle}) = {exterior * cycle}")

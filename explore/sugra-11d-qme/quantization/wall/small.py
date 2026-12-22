"""Metric evaluations of the length-five colour trees."""
from itertools import permutations, product

from sympy import Matrix, eye


def main():
    axes = tuple(eye(3).columnspace())
    orders = tuple(permutations(range(3)))
    rows = []
    for x in product(axes, repeat=5):
        row = [
            x[4].dot(x[i].cross(x[j].cross(x[k].cross(x[3]))))
            for i, j, k in orders
        ]
        if Matrix([*rows, row]).rank() > len(rows):
            rows.append(row)
            print("".join(str(axes.index(v) + 1) for v in x), *row)
        if len(rows) == 6:
            break
    assert len(rows) == 6
    minor = Matrix(rows).det()
    assert minor
    print("determinant", minor)


if __name__ == "__main__":
    main()

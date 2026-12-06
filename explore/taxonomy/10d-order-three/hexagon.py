"""A rational coefficient of the one-loop curvature in the bare ten-dimensional theory."""

from fractions import Fraction
from functools import cache
from itertools import permutations, product

from flint import fmpz_mat

from controls import split_colour
from matrix_cycle import trees
from third_order import permutation_sign, wick


def bracket(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3] for i in range(3)
    )


def pairing(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def matrix_element(colours, momenta):
    basis = tuple(tuple(int(j == k) for j in range(3)) for k in range(3))
    inputs = basis[:2]
    classical, hexagon = trees(0)[0], trees(1)[0]

    @cache
    def colour(inputs, outputs):
        return split_colour(hexagon.ga, inputs, outputs)

    @cache
    def determinant(rows):
        return int(fmpz_mat(rows).det())

    first, second = 0, 0
    for order in permutations(range(6)):
        waves = tuple(basis[colours[i]] for i in order)
        p = tuple(momenta[i] for i in order)
        ext = permutation_sign(order)
        joined = bracket(*waves[:2])
        for cut in range(5):
            if not any(joined):
                break
            q = p[2 : cut + 2] + (tuple(a + b for a, b in zip(*p[:2])),) + p[cut + 2 :]
            output = waves[2 : cut + 2] + (joined,) + waves[cut + 2 :]
            scale = ext * wick(classical.ga, 5, (cut,)) * determinant(q)
            for binding in permutations(range(2)):
                first += (
                    scale
                    * wick(hexagon.ga, 2, binding)
                    * colour(tuple(inputs[i] for i in binding), output)
                )
        scale = ext * determinant(p[:5])
        for k in range(2):
            for a, b in product(basis, repeat=2):
                cubic = pairing(bracket(a, b), inputs[k])
                if not cubic:
                    continue
                middle = (a, b, inputs[1 - k])
                for binding in permutations(range(3), 2):
                    (left,) = set(range(3)) - set(binding)
                    outside = pairing(middle[left], waves[-1])
                    if outside:
                        second += (
                            scale
                            * wick(classical.ga, 2, (k,))
                            * wick(hexagon.ga, 3, binding)
                            * cubic
                            * outside
                            * colour(tuple(middle[i] for i in binding), waves[:5])
                        )
    factor = classical.weight * hexagon.weight / 120
    return first * factor, second * factor


if __name__ == "__main__":
    momenta = tuple(tuple(int(i == j) for i in range(5)) for j in range(5)) + ((-1, 2, 1, 0, 3),)
    colours = (0, 0, 0, 1, 2, 2)
    result = matrix_element(colours, momenta)
    assert result == (Fraction(-2, 15), 0)
    print(*result, "sum", sum(result))

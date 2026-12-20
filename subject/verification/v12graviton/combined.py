"""Three inputs. Contract the two complete quartic traces and the quadratic mediator."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import factorial

from colour import commutator, dual, mul, trace, unit
from odd import beta, gamma, integral, times, wedge


def quartic(field, lower, raised):
    """All ordered positions of the two differentiated slots, preserving their labels."""
    tensor = defaultdict(Fraction)
    for i, j in product(range(len(lower)), repeat=2):
        for a, b in permutations(range(4), 2):
            word = [field] * 4
            word[a], word[b] = raised[i], raised[j]
            tensor[i, j] += trace(mul(mul(*word[:2]), mul(*word[2:])))
    return {k: v for k, v in tensor.items() if v}


def odd_factor(order, old, left, right):
    theta = (0, 1, 2)
    eta = (3, 4, 5)
    xi = (6, 7, 8)
    fermions = (9, 10, 11)
    first = integral(
        theta, times(wedge(12 + old), beta(theta, fermions, wedge(10)), gamma(theta, 1))
    )
    mediator = beta(eta, fermions, beta(xi, fermions, times(-2, wedge(9, 10))))
    term = times(
        wedge(12 + left, 12 + right),
        gamma(eta, order),
        gamma(xi, 1 - order),
        first,
        mediator,
    )
    return integral(eta, integral(xi, term)).get((12, 13, 14), 0)


def spatial(order):
    """The first derivative lands on one of three X slots. Two survive and one is contracted."""
    value = Fraction()
    for slot in range(3):
        if slot == 2:
            a, b = 1 - order, order
            coefficient = -2
        else:
            a = b = 0
            coefficient = 1
        integral = Fraction(factorial(a) * factorial(b), factorial(a + b + 3))
        # Triangle area 1/2 and two determinants with two remaining X's each.
        value += Fraction(1, 2) * 2 * 2 * coefficient * integral
    return value


def main():
    base = list(dual(3))
    lower, raised = zip(*base)
    x, y = unit(0, 1), unit(1, 0)
    output = (commutator(x, y), unit(0, 2), unit(2, 0))
    tensor_x = quartic(x, lower, raised)
    tensor_y = quartic(y, lower, raised)
    metric = {
        (a, b): trace(mul(u, v))
        for a, u in enumerate(raised)
        for b, v in enumerate(raised)
    }
    # Use i C at each vertex. The remaining overall phase is i, since
    # i (ig)^3 / i^3 = i g^3, with one vertex phase from the first triangle.
    coupling = {}
    for i, c in enumerate(output):
        for j, u in enumerate(lower):
            for k, v in enumerate(lower):
                coupling[i, j, k] = 2 * trace(mul(c, commutator(u, v)))
    parts = []
    for order in range(2):
        total = Fraction()
        for old, left, right in permutations(range(3)):
            odd = odd_factor(order, old, left, right)
            for (a, j), va in tensor_x.items():
                for (b, k), vb in tensor_y.items():
                    for (s, t), weight in metric.items():
                        u, v = (j, k) if order == 0 else (k, j)
                        total += (
                            odd
                            * va
                            * vb
                            * weight
                            * coupling[old, a, b]
                            * coupling[left, u, s]
                            * coupling[right, v, t]
                        )
        parts.append(total * spatial(order) / factorial(2))
    assert parts == [-2, -2]
    print(
        "SU(3) quartic, quartic, quadratic direct contraction in units of i (g/(32 pi^2))^3:",
        *parts,
        "sum",
        sum(parts),
    )


if __name__ == "__main__":
    main()

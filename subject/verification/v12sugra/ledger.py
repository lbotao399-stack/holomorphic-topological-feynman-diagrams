"""Direct angular and simplex bounds, support and integer checks for the five graphs."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import factorial, gcd, isqrt, lcm, prod

from cycles import EX, EY, MARK, ORDINARY, WEIGHTS, polarization
from weights import THIRD

DATA = (
    THIRD.parents[1]
    / "collaboration/current_complex/mixed_integration/six_conserving_shapes"
)
SHAPES = ((1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5))
DENOM = (158400, 285120, 332640, 798336, 997920)


def gamma(j):
    # Gamma(j+1/2) without sqrt(pi).
    return F(factorial(2 * j), 4**j * factorial(j))


def scalar(shape):
    return prod(gamma(6 - n) / factorial(n - 1) for n in shape) / (2 * gamma(6))


@cache
def triples(k):
    return [(i, j, k - i - j) for i in range(k + 1) for j in range(k - i + 1)]


@cache
def factorial_divisor(m, k):
    if k == 0:
        return 1
    if m == 0:
        return 0
    return gcd(*(factorial(i) * factorial_divisor(m - 1, k - i) for i in range(k + 1)))


def denominator(shape):
    size = 1
    for k in range(9):
        deg = k - int(k == 8)
        for e in triples(deg):
            angular = F(
                prod(
                    prod(13 - 2 * n + 2 * i for i in range(v)) for n, v in zip(shape, e)
                ),
                prod(13 + 2 * i for i in range(deg)),
            )
            for d in triples(k):
                if any(x + y > deg for x, y in zip(d, e)):
                    continue
                radial = prod(
                    F(
                        factorial(n - 1) * factorial_divisor(n - 1, t),
                        factorial(n - 1 + t),
                    )
                    for n, t in zip(shape, d)
                )
                size = lcm(size, (60480 * scalar(shape) * radial * angular).denominator)
    return size


def determinant(rows):
    rows = [list(row) for row in rows]
    scale = 1
    sign = 1
    for i in range(len(rows) - 1):
        h = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if h is None:
            return 0
        if i != h:
            rows[i], rows[h] = rows[h], rows[i]
            sign = -sign
        for j in range(i + 1, len(rows)):
            for k in range(i + 1, len(rows)):
                t = rows[j][k] * rows[i][i] - rows[j][i] * rows[i][k]
                assert t % scale == 0
                rows[j][k] = t // scale
        scale = rows[i][i]
    return sign * rows[-1][-1]


def supported(shape):
    # Planar x has labels 0,2. Planar y has labels 1,9.
    columns = (EX, EY, EX, *((0, 0, *p) for p in ORDINARY), tuple(-x for x in EY))
    nodes = {}
    for first in combinations(range(10), shape[0] - 1):
        rest = sorted(set(range(10)) - set(first))
        for second in combinations(rest, shape[1] - 1):
            third = tuple(sorted(set(rest) - set(second)))
            if shape[0] == shape[1] and second < first:
                continue
            if shape == (1, 6, 6):
                if 9 not in third:
                    continue
            elif shape[1] == shape[2] and third < second:
                continue
            labels = first + second + third
            path = [0 if i in first else 1 if i in second else 2 for i in range(10)]
            if path[0] == path[2] or path[1] == path[9]:
                continue
            rows = [
                tuple((x if path[i] != 2 else 0) for x in v)
                + tuple((x if path[i] != 0 else 0) for x in v)
                for i, v in enumerate(columns)
            ]
            vol = determinant(rows)
            if vol:
                nodes["".join(map(str, labels))] = vol
    return nodes


def upper(n):
    # Positive dyadic ceiling of sqrt(n).
    scale = 2**18
    return F(isqrt(n * scale * scale - 1) + 1, scale) if n else F()


def dot(p, q):
    return sum(x * y for x, y in zip(p, q))


@cache
def wick():
    mom = (EX, EY, (0, 0, *MARK), *((0, 0, *p) for p in ORDINARY), (-1, -1, 0, 0, 0))
    assert not any(sum(x) for x in zip(*mom))
    radius = 0
    for flags in product(range(2), repeat=len(mom)):
        vertex = [dot(flags, v) for v in zip(*mom)]
        radius = max(radius, dot(vertex, vertex))
    total = F()
    for mask, w in enumerate(WEIGHTS):
        us = (EY, (-1, 0, 0, 0, 0), EY, *((0, 0, *v) for v in polarization(mask)))
        term = F(abs(w))
        for i, u in enumerate(us):
            assert dot(u, mom[i]) == 0
            twice = sum(abs(dot(u, q)) for q in mom)
            n = dot(mom[i], mom[i]) * dot(u, u)
            term *= (upper(twice**2 + n) + upper(n)) / 2
        total += term
    bracket = 8
    return 2 * (bracket + upper(6 * bracket)) * upper(radius) ** 3 * total


def residue(path, keys, p, den):
    vals = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        name, v = line.split()
        assert name not in vals and 0 <= int(v) < p
        vals[name] = int(v)
    assert keys == vals.keys()
    return sum(vals.values()) * pow(2 * den, -1, p) % p


def verify(shape, raw):
    name = "".join(map(str, shape))
    nodes = supported(shape)
    assert 1 / scalar(shape) == raw
    residues = {1009: residue(DATA / (name + ".tsv"), nodes.keys(), 1009, raw)}
    for line in (DATA / (name + "_crt.tsv")).read_text().splitlines():
        if line.startswith("#"):
            continue
        p, z = map(int, line.split())
        assert p not in residues and all(p % k for k in range(2, isqrt(p) + 1))
        residues[p] = residue(DATA / str(p) / (name + ".tsv"), nodes.keys(), p, raw)
        assert residues[p] == z
    # Use the symmetric reconstruction expression, not successive lifting.
    modulus = prod(residues)
    scale = denominator(shape)
    orders = prod(factorial(n - 1) for n in shape)
    bound = F(scale * 60480 * orders * sum(map(abs, nodes.values())), 2 * raw) * wick()
    print(name, len(nodes), scale, modulus // (2 * bound))
    assert modulus > 2 * bound
    numerator = (
        sum(
            z * scale * (modulus // p) * pow(modulus // p, -1, p)
            for p, z in residues.items()
        )
        % modulus
    )
    if 2 * numerator > modulus:
        numerator -= modulus
    assert abs(numerator) <= bound
    rational = F(numerator, scale)
    print("  angular sum divided by pi", rational, "residue", residues[1009])
    return rational


if __name__ == "__main__":
    total = sum(verify(shape, raw) for shape, raw in zip(SHAPES, DENOM))
    assert total == 1008
    print("Five angular terms divided by pi", total)

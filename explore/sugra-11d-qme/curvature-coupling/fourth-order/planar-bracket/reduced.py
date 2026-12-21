"""Scalar H=2,T=1 theta integral and the sector linear in (tr M^3)^2."""

import json
from itertools import combinations, permutations, product
from math import factorial, lcm, prod
from pathlib import Path

from flint import fmpq, fmpz_mat, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parents[1] / "third-order/constant-forms/planar-nine/theta.json"
RING = fmpz_mpoly_ctx.get(("a", "b", "u", "v", "w", "z"))
SHAPES = ((1, 3, 3), (2, 2, 3))
ORDERS = tuple(permutations(range(4)))


def sign(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def add(p, q):
    return p[0] + q[0], p[1] + q[1]


def scale(n, p):
    return n * p[0], n * p[1]


def geometry(shape, order, waves):
    """The four columns and the six vertex areas on a routed theta."""
    a, b, *tails = RING.gens()
    conductance = (a, b, 1 - a - b)
    columns, means, paths = [], [], []
    for i, n in enumerate(shape):
        mean = (0, 0)
        path = []
        for _ in range(n - 1):
            j = len(columns)
            p = waves[order[j]]
            mean = add(mean, scale(tails[j], p))
            columns.append([*scale(int(i != 2), p), *scale(int(i != 0), p)])
            path.append(p)
        paths.append(path)
        means.append(mean)
    total = add(means[0], add(means[1], means[2]))
    currents = [add(scale(w, total), scale(-1, m)) for w, m in zip(conductance, means)]
    areas = [det(currents[0], currents[1])]
    for i, path in enumerate(paths):
        for p in path:
            areas.append(det(currents[i], p))
            currents[i] = add(currents[i], p)
    assert add(currents[0], add(currents[1], currents[2])) == (0, 0)
    areas.append(det(currents[0], currents[1]))
    return int(fmpz_mat(columns).det()), areas


def rising_odd(initial, n):
    return prod(initial + 2 * j for j in range(n))


def integral(shape, poly):
    """Integrate the positive magnitude. The relative sign is applied in the sum."""
    degrees = tuple(map(int, poly.degrees()))
    d = max(0, sum(degrees))
    angular = rising_odd(7, d)
    weights = [[rising_odd(7 - 2 * h, j) for j in range(d + 1)] for h in shape[:2]]
    remaining = [angular // rising_odd(7, j) for j in range(d + 1)]
    table = [
        [weights[0][i] * weights[1][j] * remaining[i + j] for j in range(d + 1 - i)]
        for i in range(d + 1)
    ]
    common = lcm(*range(1, d + 3))
    divisions = [0] + [common // j for j in range(1, d + 3)]
    numerator = 0
    if shape == (1, 3, 3):
        for (i, j, u, v, w, z), c in poly.terms():
            numerator += (
                int(c)
                * table[i][j]
                * divisions[v + 1]
                * divisions[u + v + 2]
                * divisions[z + 1]
                * divisions[w + z + 2]
            )
    else:
        assert shape == (2, 2, 3)
        for (i, j, u, v, w, z), c in poly.terms():
            numerator += (
                int(c)
                * table[i][j]
                * divisions[u + 1]
                * divisions[v + 1]
                * divisions[z + 1]
                * divisions[w + z + 2]
            )
    # Gamma factors / pi, times 1/2. The path simplex factorials cancel here.
    prefactor = fmpq(prod(rising_odd(1, 3 - h) for h in shape), rising_odd(1, 3))
    return prefactor * fmpq(numerator, 4 * angular * common**4)


def finite_waves(r, s):
    return ((1, 0), (0, 1), (r, s), (-1 - r, -1 - s))


def generic(shape, waves, j):
    value = RING.constant(0)
    for order in ORDERS:
        d, areas = geometry(shape, order, waves)
        if not d:
            continue
        term = d * sign(order) * prod(areas)
        if j == 1:
            term *= sum(a * a for a in areas)
        elif j == 2:
            squared = [a * a for a in areas]
            term *= 3 * sum(a * a for a in squared) + 10 * sum(
                a * b for a, b in combinations(squared, 2)
            )
        else:
            assert j == 0
        value += term
    return integral(shape, value) / (10 if j == 2 else 1)


def log_values(name):
    lines = (HERE / name).read_text().splitlines()
    row = next(line.split()[1:] for line in lines if line.startswith("weighted "))
    return [fraction(n) for n in row]


def fraction(value):
    a, b = map(int, value.split("/"))
    return fmpq(a, b)


def generic_tests():
    original = json.loads(ORIGINAL.read_text())
    old = {(2, t["y"]): fraction(t["weighted"]) for t in original["totals"]}
    marked = dict(zip(old, log_values("marked.log"), strict=True))
    fifth = dict(zip(((1, 2), (2, 3), (1, 3)), log_values("fifth.log"), strict=True))
    print("site order, p2, 133, 223, 11d weighted sum")
    for j, expected in enumerate((old, marked, fifth)):
        for (r, s), target in expected.items():
            first, second = [generic(shape, finite_waves(r, s), j) for shape in SHAPES]
            assert 8 * (first - second) == target
            print(j, (r, s), first, second, target, flush=True)


def soft_waves(t):
    return ((-2 * t, -t), (1, 0), (0, 1), (-1 + 2 * t, -1 + t))


def derivatives(shape, slot):
    """Sum all six placements of the three nonsoft labels for one soft slot."""
    basis = None
    zeroth = RING.constant(0)
    first = [RING.constant(0) for _ in range(5)]
    for order in ORDERS:
        if order[slot] != 0:
            continue
        chi = sign(order)
        d0, b = geometry(shape, order, soft_waves(0))
        assert not d0 and not b.pop(slot + 1)
        if basis is None:
            basis = [chi * z for z in b]
        assert all(x == chi * y for x, y in zip(b, basis, strict=True))
        dp, ap = geometry(shape, order, soft_waves(1))
        dm, am = geometry(shape, order, soft_waves(-1))
        linear = ap.pop(slot + 1)
        assert am.pop(slot + 1) == -linear
        assert all(a + c == 2 * x for a, c, x in zip(ap, am, b, strict=True))
        assert (dp + dm) % 2 == 0
        # One sign from the permutation, one for each odd area power at t=0.
        zeroth += ((dp + dm) // 2) * linear
        for i, (a, x) in enumerate(zip(ap, b, strict=True)):
            first[i] += chi * ((dp - dm) // 2) * linear * (a - x)
    return basis, zeroth, first


def signed_powers(shape):
    for slot in range(4):
        b, zeroth, first = derivatives(shape, slot)
        for choices in product((-1, 1), repeat=4):
            signs = (1, *choices)
            power = sum(i * j for i, j in zip(signs, b))
            deriv = sum(i * j for i, j in zip(signs, first))
            yield power, prod(signs) * zeroth, prod(signs) * deriv


def soft_terms(shape, top):
    terms = list(signed_powers(shape))
    for j in range(top + 1):
        n = 2 * j + 5
        poly = RING.constant(0)
        for power, zeroth, deriv in terms:
            poly += (power ** (n - 1)) * (zeroth * power + n * deriv)
        result = integral(shape, poly) * 6**j / (16 * factorial(n))
        del poly
        yield result


def coefficients(top):
    known = {
        3: fmpq(-323, 675675),
        4: fmpq(-6200209, 45831035250),
        5: fmpq(-19736083, 1229799445875),
    }
    print("order, cubic soft heat, action coefficient of d^(k-3) V")
    previous = 0
    for k, (a, b) in enumerate(
        zip(*(soft_terms(shape, top - 3) for shape in SHAPES), strict=True), start=3
    ):
        heat = 384 * (a - b)
        c = (6 * previous - heat) / (2 * k * (2 * k + 1))
        if k in known:
            assert c == known[k]
        assert c != 0
        print(k, heat, c, flush=True)
        previous = c


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    generic_tests()
    coefficients(9)

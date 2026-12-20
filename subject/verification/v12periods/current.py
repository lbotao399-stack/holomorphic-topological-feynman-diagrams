"""Independent K33 current. Tree flows, complementary cycle minors and three stars."""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path

from flint import fmpz_mpoly_ctx
from integer_cores import K33, det_inverse, loops
from odd_cores import combine, value

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "evaluator/review3/bulk"))
from controls import direct

EDGES = range(9)
LAM = (1, -1, 0, 1, 0, -1)
KAPPA = (2, -1, 3, 1, -2, -3)


def bigon():
    # Integrate d[u(2-u^2)^j] to obtain the moments of the exponential argument.
    moment = F(1, 2)
    partial = -4 * moment
    for j in range(1, 25):
        moment = (1 - F(7, 4) ** j / 2 + 4 * j * moment) / (2 * j + 1)
        previous = partial
        partial -= 4 * (-1) ** j * moment / factorial(j)
    assert F(-496769616816, 10**12) < partial < previous < F(-496769616815, 10**12)
    print("bigon scaled endpoints", partial * 10**12 // 1, previous * 10**12 // 1 + 1)


def trees(times):
    # For each edge in T, removing e determines the positive tail side.
    u = 0
    y = [0] * 9
    kappa = [0] * 9
    pairs = Counter()
    for tree in combinations(EDGES, 5):
        if loops(K33, tree):
            continue
        weight = prod(times[j] for j in EDGES if j not in tree)
        u += weight
        for e in tree:
            left = {K33[e][0]}
            while True:
                previous = len(left)
                for f in tree:
                    if f != e and not left.isdisjoint(K33[f]):
                        left.update(K33[f])
                if previous == len(left):
                    break
            assert K33[e][1] not in left
            y[e] += weight * sum(LAM[v] for v in left)
            kappa[e] += weight * sum(KAPPA[v] for v in left)
            for f in EDGES:
                if f not in tree and e < f:
                    a, b = K33[f]
                    pairs[e, f] += ((a in left) - (b in left)) * (weight // times[f])
    assert len(u) == 81
    return u, y, pairs, kappa


def minor(subset):
    matrix = [
        [
            (int(a == i) - int(a == 2)) * (int(b == j) - int(b == 5))
            for a, b in (K33[e] for e in subset)
        ]
        for i, j in product(range(2), range(3, 5))
    ]
    return int(det_inverse(matrix)[0])


def fourier(times, u, y, pairs, kappa, base):
    # Strip the exponential at r t. The marked coefficient times r^3 is quadratic.
    U = int(u(*times))
    k = [F(int(x(*times)), U) for x in kappa]
    j = [F(int(x(*times)), U) for x in y]
    w = {pair: F(int(x(*times)), 2 * U) for pair, x in pairs.items()}
    energy = sum(t * x * x for t, x in zip(times, k, strict=True))
    linear = F()
    quadratic = F()
    for real in combinations(range(1, 9), 4):
        hol = tuple(e for e in range(1, 9) if e not in real)
        orientation = (
            minor(real) * minor(hol) * (-1) ** sum(i > j for i in real for j in hol)
        )
        if not orientation:
            continue
        factor = orientation * j[0] * prod(j[e] for e in hol) / times[0]
        linear -= factor * sum(
            w[pair] * prod(k[e] for e in real if e not in pair)
            for pair in combinations(real, 2)
        )
        quadratic += factor * prod(k[e] for e in real)
    assert energy > 0 and linear and quadratic
    for r in [F(1, 5), F(2), F(5, 2)]:
        p, uu, e = direct(
            K33,
            [r * t for t in times],
            [[x] for x in LAM[:-1]],
            [[x] for x in KAPPA[:-1]],
            [(0, 0)],
            stripped=True,
        )
        assert e == r * energy and uu == r**4 * U
        assert p * r**3 == base + r * linear + r * r * quadratic


def numerator():
    ring = fmpz_mpoly_ctx.get(tuple(f"t{e}" for e in EDGES))
    times = ring.gens()
    u, y, pairs, kappa = trees(times)
    total = 0
    count = 0
    for real in combinations(range(1, 9), 4):
        hol = tuple(e for e in range(1, 9) if e not in real)
        orientation = (
            minor(real) * minor(hol) * (-1) ** sum(i > j for i in real for j in hol)
        )
        if not orientation:
            continue
        a, b, c, d = real
        wick = (
            pairs[a, b] * pairs[c, d]
            + pairs[a, c] * pairs[b, d]
            + pairs[a, d] * pairs[b, c]
        )
        total += orientation * wick * prod(y[e] for e in hol)
        count += 1
    factor = times[0] * u**3
    bare = total // factor
    assert total == bare * factor
    marked = bare * y[0]
    print(
        "trees",
        len(u),
        "partitions",
        count,
        "bare and marked terms",
        len(bare),
        len(marked),
    )
    for times in [tuple(range(2, 11)), (3, 2, 7, 5, 11, 13, 23, 17, 19)]:
        src = [[a] for a in LAM[:-1]]
        for poly, word in [(bare, []), (marked, [(0, 0)])]:
            p, U, _ = direct(K33, times, src, [[0]] * 5, word)
            assert int(u(*times)) == U and int(poly(*times)) == 4 * p * U ** (
                3 + len(word)
            )
        fourier(
            times, u, y, pairs, kappa, F(int(marked(*times)), 4 * int(u(*times)) ** 4)
        )
    print(
        "grounded Laplacian and exterior products at two points, six Fourier scales PASS"
    )
    return bare, marked


def grouped(poly, q):
    perms = []
    for s, t in product(permutations(range(3)), repeat=2):
        perms.append(tuple(3 * i + j for i in s for j in t))
        perms.append(tuple(3 * j + i for i in s for j in t))
    rows = Counter()
    for expo, c in poly.terms():
        powers = tuple(1 + int(j) for j in expo)
        assert sum(powers) == 4 * q
        rep = min(tuple(powers[i] for i in p) for p in perms)
        rows[rep] += int(c)
    print(
        "pole",
        q,
        "orbits",
        len(rows),
        "nonzero",
        sum(bool(c) for c in rows.values()),
        flush=True,
    )
    # Check every collected orbit including the ones cancelling by symmetry.
    return combine((F(c, 4), value(K33, a, q)) for a, c in rows.items())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    bigon()
    assert sum(LAM) == sum(KAPPA) == 0
    bare, marked = numerator()
    zero = grouped(bare, F(9, 2))
    answer = grouped(marked, F(11, 2))
    assert zero == (0, 0)
    print("bare", *zero, "marked", *answer)
    assert answer == (F(2243, 4725), -F(121, 2520))
    print("PASS")

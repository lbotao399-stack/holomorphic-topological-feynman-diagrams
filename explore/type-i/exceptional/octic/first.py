"""Order-one closed and unrestricted gauge comparison. No external packages."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import factorial, prod


def e8():
    # Twice the root coordinates in an orthonormal frame.
    simple = [(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)]
    for i in range(6):
        simple.append((0,) * i + (-2, 2) + (0,) * (6 - i))
    roots = [r for r in product((-1, 1), repeat=8) if prod(r) == 1]
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            r = [0] * 8
            r[i], r[j] = a, b
            roots.append(tuple(r))

    def coordinates(x):
        return tuple(sum(a * b for a, b in zip(x, h)) // 4 for h in simple)

    dynkin = [tuple(i for i, x in enumerate(coordinates(r)) if x == -1) for r in simple]
    assert len(set(roots)) == 240
    return [coordinates(r) for r in roots], dynkin


ROOTS, NEIGHBOURS = e8()
RHO = (1,) * 8


def fold(x):
    sign = 1
    while True:
        for i, v in enumerate(x):
            if not v:
                return None, 0
            if v < 0:
                sign = -sign
                x[i] = -v
                for j in NEIGHBOURS[i]:
                    x[j] += v
                break
        else:
            return tuple(x), sign


def powers(n, odd):
    # Newton identities. Multiplication by an Adams power uses reflection
    # of rho-shifted weights one root at a time. No irreducible table.
    ring = [{RHO: 1}]
    for k in range(1, n + 1):
        acc = Counter()
        for j in range(1, k + 1):
            s = (-1) ** (j - 1) if odd else 1
            for w, h in ring[k - j].items():
                acc[w] += 8 * h * s
                for root in ROOTS:
                    y, t = fold([a + j * b for a, b in zip(w, root)])
                    if t:
                        acc[y] += s * t * h
        assert all(a >= 0 and a % k == 0 for a in acc.values())
        ring.append({w: a // k for w, a in acc.items() if a})
    return [m.get(RHO, 0) for m in ring]


def check_first():
    ext = powers(16, True)
    sym = powers(5, False)
    print("invariant exterior powers", ext)
    print("invariant symmetric powers", sym)
    assert [i for i, d in enumerate(ext) if d] == [0, 3, 15] and sum(ext) == 3
    assert sym == [1, 0, 1, 0, 1, 0]
    degrees = Counter()
    for z1, z2 in product((0, 3, 15), repeat=2):
        for j, k, b, m in product(range(3), range(3), range(2), range(2)):
            weight = 2 * (j + k + b) + 4 * m
            if weight > 5:
                continue
            h = 5 - weight
            length = z1 + z2 + 2 * (j + k) + b + 3 * m
            degrees[length - h, h] += 1
    target = sorted((t, h, n) for (t, h), n in degrees.items() if 9 <= t <= 11)
    print("degrees 9 through 11, ordered as length / exterior / dimension", target)
    assert target == [(9, 1, 3), (10, 5, 2)]
    possible = []
    for b, m in product(range(3), range(2)):
        h = 5 - 2 * b - 4 * m
        if h > 0:
            possible.append((b, m, h, b + 3 * m - h))
    print("closed-only upper bound (b,mu,h,total)", possible)
    assert max(row[-1] for row in possible) == 2


def spin():
    # A Clifford blade is the set of used axes, in increasing order.
    blade = set()
    sign = 1
    for i in range(1, 16):
        for j in (i, 16):
            sign *= (-1) ** sum(k > j for k in blade)
            blade ^= {j}
    assert blade == set(range(1, 17)) and sign == -1
    # gamma_1 ... gamma_16 = +1 on the specified half spin.
    raw = Fraction(128 * sign, 2**15)
    bottom = -factorial(7) * raw
    print("ordered half-spin, transgressed alternating coefficient", raw, bottom)
    assert bottom == Fraction(315, 16)


def parts(n, k=1):
    if n == 0:
        yield ()
    for i in range(k, n + 1):
        for p in parts(n - i, i):
            yield (i, *p)


def dshape():
    answer = Fraction()
    for lengths in parts(12):
        subset = [1] + [0] * 6
        wedge = [(-1) ** k for k in range(7)]
        for m in lengths:
            for k in range(6, m - 1, -1):
                subset[k] += subset[k - m]
                wedge[k] -= (-1) ** m * wedge[k - m]
        denominator = prod(factorial(t) * m**t for m, t in Counter(lengths).items())
        colour = subset[6] - subset[5]
        kin = wedge[5] ** 2 - wedge[4] * wedge[6]
        answer += Fraction((-1) ** (12 - len(lengths)) * colour * kin, denominator)
    print("conserved (6,6) multiplicity", answer)
    assert answer == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_first()
    spin()
    dshape()

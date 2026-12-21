"""Two-insertion chiral heat wheels and the interval anomaly. Standard library."""

from collections import Counter
from fractions import Fraction as Rat
from itertools import combinations, combinations_with_replacement, pairwise, product


def wheel():
    # After stripping the external determinant, the two incoming currents
    # at p,-p are -t*p and (1-t)*p. Normalize each vector by its own p.
    def integrate(first, second):
        return sum(
            w * first(t) * second(t)
            for t, w in [(0, Rat(1, 6)), (Rat(1, 2), Rat(2, 3)), (1, Rat(1, 6))]
        )

    def gauge(t):
        return 1

    def vector(t):
        return Rat(1, 2) - t

    def reverse(t):
        return -vector(t)

    assert integrate(gauge, vector) == integrate(reverse, gauge) == 0
    assert integrate(gauge, gauge) == 1
    assert integrate(vector, reverse) == -Rat(1, 12)
    print("directed cycle (gauge, mixed, tangent)", 1, 0, integrate(vector, reverse))


def square(row, weight, factor):
    # Each charge is (axis, integer coefficient). Mixed entries are not doubled.
    for i, x in weight:
        for j, y in weight:
            if i <= j:
                row[i, j] += factor * x * y


def chiral(row, left, real, *reps):
    # In units 1/48: 24*w^2 - 2*p1(T2) per complex left mover.
    sign = 1 if left else -1
    for parts in product(*reps):
        square(row, sum(parts, ()), sign * (12 if real else 24))
        row["p"] -= sign * (1 if real else 2)


def doublet(name):
    return [((name, i),) for i in (-1, 1)]


def orthogonal(q, prefix):
    return [w for i in range(q // 2) for w in doublet(f"{prefix}{i}")] + [()] * (q % 2)


def restriction():
    # D8 roots plus one chiral spinor. Use twice the weights.
    vector = orthogonal(16, "m")
    roots = [a + b for a, b in combinations(vector, 2) if a[0][0] != b[0][0]]
    spin = [
        tuple((f"m{i}", x) for i, x in enumerate(word))
        for word in product((-1, 1), repeat=8)
        if word.count(-1) % 2 == 0
    ]
    assert len(roots) == 112 and len(spin) == 128
    gram = Counter()
    for w in roots:
        square(gram, w, 4)
    for w in spin:
        square(gram, w, 1)
    for w in vector:
        square(gram, w, -4 * 30)
    assert not any(gram.values())
    print("Tr248 / tr16 at degree two", 30)


def node(q, end):
    row = Counter()
    L, R, I, F = map(doublet, "LRIF")
    if end:
        g = orthogonal(q, "g")
        anti = [u + v for u, v in combinations(g, 2)]
        sym = [u + v for u, v in combinations_with_replacement(g, 2)]
        chiral(row, True, True, anti, R, I)
        chiral(row, False, True, sym, L, I)
        chiral(row, True, True, g, orthogonal(16, "m"))
    else:
        g = [((f"g{i}", 1),) for i in range(q)]
        adj = [u + ((j, -1),) for u, ((j, _),) in product(g, repeat=2)]
        chiral(row, True, True, adj, R, I)
        chiral(row, False, True, adj, L, I)
        chiral(row, False, False, g, I)
        chiral(row, True, False, g, F)
    # Compare every coefficient, including all gauge and mixed entries.
    target = Counter()
    if end:
        target["L", "L"] = -24 * q * (q + 1)
        target["R", "R"] = 24 * q * (q - 1)
        target["p"] = -12 * q
        for i in range(8):
            target[f"m{i}", f"m{i}"] = 24 * q
    else:
        target["L", "L"] = -48 * q * q
        target["R", "R"] = 48 * q * q
        target["F", "F"] = 48 * q
    target["I", "I"] = -48 * q
    assert row == target
    return row


def link(q, r, end_left, end_right):
    def weights(n, prefix, end):
        if end:
            return orthogonal(n, prefix)
        return [((f"{prefix}{i}", 1),) for i in range(n)]

    row = Counter()
    for u, v in product(weights(q, "g", end_left), weights(r, "h", end_right)):
        w = u + tuple((j, -x) for j, x in v)
        for s in (-1, 1):
            d = tuple((i, s * x) for i, x in w)
            chiral(row, True, False, [d + (("L", 1),)])
            chiral(row, False, False, [d + (("R", -1),)])
    assert row == Counter({("L", "L"): 48 * q * r, ("R", "R"): -48 * q * r})


def compare(q, local):
    # Coefficients in order L,R,p,x1,x2,I,F, with denominator 4.
    # In a local chain the last entry is the exterior multiplicity zero.
    jumps = [u - v for u, v in pairwise(q)]
    d = sum(x * x for x in jumps)
    t = q[0] + q[-1]
    inflow = [2 * (d + t), 2 * (t - d), -t, -4 * q[0], -4 * q[-1], 0, 0]
    if local:
        for j, x in enumerate(jumps, 1):
            inflow[5] += 4 * j * x
            inflow[6] -= 4 * (j - 1) * x
    fields = [0] * 7
    for i, r in enumerate(q):
        if i == 0 or i == len(q) - 1:
            fields[0] += 2 * r * (r + 1)
            fields[1] -= 2 * r * (r - 1)
            fields[2] -= r
            fields[3 if i == 0 else 4] -= 4 * r
        else:
            fields[0] += 4 * r**2
            fields[1] -= 4 * r**2
            if local:
                fields[6] -= 4 * r
        if local:
            fields[5] += 4 * r
        if i:
            fields[0] -= 4 * q[i - 1] * r
            fields[1] += 4 * q[i - 1] * r
    assert fields == inflow
    return fields


def check():
    wheel()
    restriction()
    for q in range(1, 25):
        for end in (True, False):
            node(q, end)
    print("orthogonal and unitary node ranks 1..24, all Cartan coefficients PASS")
    for q, r, e, f in product(range(1, 10), range(1, 10), (True, False), (True, False)):
        link(q, r, e, f)
    print("local link polynomials", 9**2 * 4)
    counts = [0, 0]
    for n in range(1, 25):
        for local in (True, False):
            size = n if local else n + 1
            for m in (1, 2):
                for sites in combinations_with_replacement(range(size), m):
                    q = [sites.count(i) for i in range(n + 1)]
                    compare(q, local)
                    counts[int(local)] += 1
        for r in (1, 2, 3, 7):
            assert compare([r] * (n + 1), False) == [
                4 * r,
                4 * r,
                -2 * r,
                -4 * r,
                -4 * r,
                0,
                0,
            ]
    print("quadratic interpolation tests, compact / local", *counts)
    print("uniform strings with 1..24 interior branes, 4 multiplicities PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()

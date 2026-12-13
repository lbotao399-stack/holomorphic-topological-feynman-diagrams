"""Exact physical sign certificates on six terminal vertices. Python 3.10+, standard library."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import prod, isqrt, lcm
from hashlib import sha256
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
SCALE = 10**20


def require(ok, explanation):
    if not ok:
        raise ArithmeticError(explanation)


def graph(edges):
    """Exhaust the vertex automorphisms and the complementary tree bases."""
    vertices = sorted(set(v for edge in edges for v in edge))
    require(len(vertices) == 6 and len(edges) == 9, "Terminal graph size")
    slots = {frozenset(e): i for i, e in enumerate(edges)}
    maps = []
    for p in permutations(vertices):
        images = dict(zip(vertices, p))
        perm = tuple(slots.get(frozenset((images[a], images[b]))) for a, b in edges)
        if None not in perm and set(perm[:2]) == {0, 1}:
            maps.append(perm)

    @cache
    def canonical(p):
        return min(tuple(p[i] for i in perm) for perm in maps)

    def forest_rank(mask):
        components = {v: {v} for v in vertices}
        rank = 0
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1 and components[a] != components[b]:
                block = components[a] | components[b]
                for v in block:
                    components[v] = block
                rank += 1
        return rank

    bases = []
    subsets = []
    for mask in range(1, 511):
        h = mask.bit_count() - forest_rank(mask)
        if not h and mask.bit_count() == 5:
            bases.append(tuple(1 - (mask >> i & 1) for i in range(9)))
        prev = [mask ^ (1 << i) for i in range(9) if mask >> i & 1]
        subsets.append(((mask & -mask).bit_length() - 1, prev, h))
    return canonical, bases, subsets


def doubled(p):
    return tuple(2 * x + 2 + (i < 2) for i, x in enumerate(p))


def face_check(p, pole, subsets):
    """Strict doubled convergence margins and the exact largest-tree upper bound."""
    weights = doubled(p)
    require(len(p) == 9 and min(weights) > 0 and sum(weights) == 4 * pole, "Scalar homogeneity")
    sums = [0]
    margin = 4 * pole
    denominator = lcm(*range(1, 4 * pole + 1))
    values = [1]
    for i, prev, h in subsets:
        total = weights[i] + sums[prev[0]]
        sums.append(total)
        diff = total - pole * h
        require(diff > 0, ("Divergent subset", p, len(sums) - 1))
        margin = min(margin, diff)
        values.append(sum(values[j] for j in prev) * (denominator // diff))
    upper = Fraction(2**8 * sum(values[511 ^ (1 << i)] for i in range(9)), denominator**8)
    return margin, upper


def lower(p, bases):
    """Jensen over each largest-coordinate sector. Round down after the square root."""
    beta = doubled(p)
    mass = prod(beta)
    common = lcm(*(11 * b + 52 * s for b in beta for s in (0, 1)))
    moments = [0] * 9
    for u in bases:
        factors = [11 * b + 52 * x for b, x in zip(beta, u)]
        num = prod(common // f for f in factors)
        for i, f in enumerate(factors):
            moments[i] += num * f
    result = 0
    for b, n in zip(beta, moments):
        m = Fraction(4**8 * b, mass)
        s = Fraction(52**8 * n, common**9)
        squared = SCALE**2 * m**15 / s**13
        result += isqrt(squared.numerator // squared.denominator)
    return Fraction(result, SCALE)


def certify(row, bases, canonical, subsets, witness):
    """Subtract a signed sum of integrated zero derivatives, then test every integer."""
    denominator = witness["denominator"]
    require(isinstance(denominator, int) and denominator > 0, "Certificate denominator")
    residual = Counter()
    for p, c in row.items():
        if not c:
            continue
        weight = -denominator * c
        require(weight.denominator == 1, "Uncleared rank coefficient")
        residual[canonical(p)] += weight.numerator
    margin = 52
    for key, vector in witness["powers"].items():
        p = tuple(map(int, key))
        require(len(vector) == 8 and all(isinstance(w, int) for w in vector), "Euler vector")
        margin = min(margin, face_check(p, 11, subsets)[0])
        beta = doubled(p)
        for u in bases:
            index = canonical(tuple(map(int.__add__, p, u)))
            coefficient = sum(w * (b - 11 * d) for w, b, d in zip(vector, beta, u))
            residual[index] -= coefficient
    require(min(residual.values()) >= 0 and max(residual.values()) > 0, "Strict positive expansion")
    positive = tuple(sorted((p, n) for p, n in residual.items() if n))
    digest = sha256(json.dumps(positive, separators=(",", ":")).encode()).hexdigest()
    return dict(
        primitive_rows=len(witness["powers"]),
        minimum_primitive_margin_twice=margin if witness["powers"] else None,
        positive_rows=len(positive),
        residual_sha256=digest,
    ), {p: Fraction(v, denominator) for p, v in positive}


def family(base, block, witnesses):
    canonical, bases, subsets = graph(block["edges"])
    require(len(bases) == block["trees"], "Tree count")
    target = [Counter() for _ in range(4)]
    for a, *_, r in block["rows"]:
        p = tuple((v - 2 - (i < 2)) // 2 for i, v in enumerate(a))
        require(tuple(a) == doubled(p) and canonical(p) == p, "Powers and symmetry")
        for h, c in enumerate(r):
            target[h][p] += Fraction(c)
    ratio = Fraction({59: 131, 286: 19, 383: 35}[base], 192)
    require(all(target[1][p] == c * ratio for p, c in target[0].items()), "Second channel")
    if base != 383:
        require(not any(target[3].values()), "Absent degree six")

    @cache
    def estimates(p):
        margin, upper = face_check(p, 13, subsets)
        return margin, lower(p, bases), upper

    report = {}
    coefficients = {}
    for index in ((0, 2, 3) if base == 383 else (0, 2)):
        degree = str(index * 2)
        if base == 383 and not index:
            witness = dict(denominator=lcm(*(v.denominator for v in target[index].values())), powers={})
        else:
            witness = witnesses[degree]
        metadata, numerator = certify(target[index], bases, canonical, subsets, witness)
        low = high = Fraction(0)
        margin = 52
        for p, c in numerator.items():
            d, a, b = estimates(p)
            margin = min(d, margin)
            low += c * a
            high += c * b
        require(0 < low < high, "Period bounds")
        report[degree] = dict(**metadata, minimum_final_margin_twice=margin)
        coefficients[degree] = (low, high)
    coefficients["2"] = tuple(x * ratio for x in coefficients["0"])
    return report, coefficients


def main():
    table = json.loads((HERE.parent / "two.json").read_text())
    inputs = json.loads((HERE / "witnesses.json").read_text())
    require(set(inputs) == set(table) == {"59", "286", "383"}, "Three families")
    sums = Counter()
    report = {}
    for base, block in table.items():
        report[base], channels = family(int(base), block, inputs[base])
        for degree, pair in channels.items():
            for i, b in enumerate(pair):
                sums[degree, i] += b
    bounds = {}
    for k in ("0", "2", "4", "6"):
        lo = sums[k, 0] * SCALE
        hi = sums[k, 1] * SCALE
        bounds[k] = [lo.numerator // lo.denominator, -(-hi.numerator // hi.denominator)]
        require(0 < bounds[k][0] < bounds[k][1], "Strict rank bounds")
    print(
        json.dumps(
            dict(certificates=report, scale=SCALE, negative_coefficients_between=bounds), indent=2
        )
    )


if __name__ == "__main__":
    main()

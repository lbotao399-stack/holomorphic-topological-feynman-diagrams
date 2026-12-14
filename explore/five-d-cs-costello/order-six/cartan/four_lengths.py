"""Four-edge integration. All labelled affine data by cotrees and a complete elementary control."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from math import prod, comb
import json
import sympy as sp
from flint import fmpq as Q

from tripod import moments

here = Path(__file__).resolve().parent


def cotrees(E):
    for row in combinations(range(15), 6):
        c = list(range(10))
        for i, (a, b) in enumerate(E):
            if i in row:
                continue
            u, v = c[a], c[b]
            if u == v:
                break
            c = [u if t == v else t for t in c]
        else:
            assert len(set(c)) == 1
            yield sum(1 << i for i in row), prod(i + 1 for i in row)


def pencil(cots, arms, edge):
    # Compute all coefficients in the four chosen variables in one pass.
    i, j, k, l = map(lambda e: 1 << e, (*arms, edge))
    values = [0] * 16
    for m, f in cots:
        values[bool(i & m) + 2 * bool(j & m) + 4 * bool(k & m) + 8 * bool(l & m)] += f
    out = []
    for s in (0, 1):
        d = [
            v // prod(t + 1 for j, t in enumerate((*arms, edge)) if mask >> j & 1)
            for mask, v in enumerate(values)
            if mask >> 3 == s
        ]
        c, x, y, A, z, f, g, h = d
        assert not h and A == f == g and not (x + y + z) % 2
        semi = (x + y + z) // 2
        out.append([A, c, semi - x, semi - y, semi - z])
    b, t = out
    assert min(*b, *t) >= 0 and min(b[0], t[0], t[1]) > 0
    for y in (0, 1, 3):
        A, C, B1, B2, B3 = [u + v * y for u, v in zip(b, t)]
        assert A * C == B1 * B2 + B2 * B3 + B3 * B1
        if y:
            assert min(B1, B2, B3) > 0
    return b, t


def example():
    # Contract degree 22 and 23 polynomials at a=(1,1,1) before any change of roots.
    table = moments((1, 1, 1))
    sums = [[Q(0)] * 4 for _ in range(2)]
    terms = 0
    for i in range(12):
        for j in range(12 - i):
            weight = comb(11, i) * comb(11 - i, j)
            for shift in (0, 1):
                for l, x in enumerate(table[11 - i + shift, 11 - j, i + j]):
                    sums[shift][l] += weight * x
            terms += 1
    assert sums[0] == [2, Q(-2, 3), Q(-2, 3), Q(-2, 3)]
    combined = [a - b for a, b in zip(sums[1], sums[0])]
    assert combined[0] == -2 and sum(combined[1:]) == Q(10, 3)
    t = sp.Symbol("t", positive=True)
    a = (t * t - 1) / 2
    z = sp.atan(1 / t)
    theta = sp.pi / 2 - 2 * z
    primitive = t + 3 * sp.atan(t) - t**2 * z + theta / a
    integrand = 2 + 1 / a - t * (theta / a**2 + 2 * z)
    assert sp.cancel(sp.diff(primitive, t) - integrand) == 0
    at_one = primitive.subs(t, sp.sqrt(3))
    at_infinity = sp.limit(primitive, t, sp.oo)
    assert (
        sp.simplify(
            (at_infinity - at_one) * sp.Rational(2, 3)
            - (5 * sp.pi / 9 - 2 * sp.sqrt(3) / 3)
        )
        == 0
    )
    return dict(
        terms=terms, vector=list(map(str, combined)), value="5*pi/9-2*sqrt(3)/3"
    )


def main():
    cores = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    ids = sorted(map(int, json.loads((here / "core.json").read_text())["ranks"]))
    digest = sha256()
    counts = Counter()
    trees = {}
    for g in ids:
        E = cores[g]["edges"]
        cots = list(cotrees(E))
        trees[g] = len(cots)
        for v in range(10):
            arms = [i for i, h in enumerate(E) if v in h]
            for e in range(15):
                if e in arms:
                    continue
                b, t = pencil(cots, arms, e)
                counts["choices"] += 1
                counts["zero_C_at_origin"] += int(b[1] == 0)
                counts["proportional"] += int(b[0] * t[1] == b[1] * t[0])
                counts["vanishing_arm_slope"] += int(0 in t[2:])
                digest.update((",".join(map(str, [g, v, e, *b, *t])) + "\n").encode())
    assert counts["choices"] == 1680
    return dict(
        counts=counts, trees=trees, sha256=digest.hexdigest(), example=example()
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))

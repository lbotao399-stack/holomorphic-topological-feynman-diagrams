"""Verify the rational two-graviton primitive in all components, without a rank test."""

import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd, lcm
from pathlib import Path

import band
from descendants import lower, three
from operators import (
    N,
    base,
    cartan,
    fermions,
    graviton,
    middle,
    primary_at,
    restrict,
    square,
    top,
    translate,
)

DEN = 145675530


def jet_pairs():
    # One plus and one minus jet in a spin singlet, including ghost jets.
    letters = [N.lid(j, 1, 0, c) for j, c in product(range(8), range(3))]
    result = defaultdict(list)

    def swap(x):
        return N.lid(N.LJ[x], 0, 1, N.LC[x])

    for x, y in combinations_with_replacement(letters, 2):
        if x == y and not N.LPAR[x]:
            continue
        d = 6 - N.pc(N.LJ[x]) - N.pc(N.LJ[y])
        result[d, band.weight((x, y))].append(((x, swap(y)), (swap(x), y)))
    return result


def ordinary(d):
    result = defaultdict(list)
    for i in range(d // 2 + 1):
        for u in combinations_with_replacement(band.scalars, i):
            for v in combinations(fermions, d - 2 * i):
                m = tuple(sorted(u + v))
                result[band.weight(m)].append(m)
    return result


def raw():
    # Defects (4,4,2) and even total length. Suppress undifferentiated f only.
    seen = set()
    ordinary_by_d = {}
    for (d, wt), block in jet_pairs().items():
        if d not in ordinary_by_d:
            ordinary_by_d[d] = ordinary(10 - d)
        other = tuple(a - b for a, b in zip((0, -2, 0), wt))
        for m in ordinary_by_d[d].get(other, ()):
            for a, b in block:
                s, u = N.ksort(m + a)
                t, v = N.ksort(m + b)
                assert s and t and (u != v or s == -t)
                p = {u: s, v: -t}
                if min(p) in seen:
                    continue
                seen.update(p)
                w = {
                    y: sign * c
                    for x, c in p.items()
                    for sign, y in [band.weyl(x, len(m))]
                }
                seen.update(w)
                h = N.plin([(1, p), (1, w)])
                if h:
                    yield h


def integral(p):
    den = lcm(*(x.denominator for x in p.values()))
    nums = {m: int(x * den) for m, x in p.items()}
    common = gcd(*nums.values())
    return {m: c // common for m, c in nums.items()}


def basis():
    # Row-reduced flavour kernels, sorted by the number of each colour and type.
    def label(m):
        return tuple(sorted((N.pc(N.LJ[x]), N.LC[x], N.LP[x] + N.LQ[x]) for x in m))

    blocks = defaultdict(list)
    for v in raw():
        blocks[min(map(label, v))].append(v)
    assert sum(map(len, blocks.values())) == 16560
    vectors = []
    for key in sorted(blocks):
        block = blocks[key]
        images = [
            {
                (i,) + m: c
                for i, op in enumerate((N.D_12, N.D_23))
                for m, c in N.apply(op, p).items()
            }
            for p in block
        ]
        vectors.extend(integral(v) for v in band.linear_kernel(images, block))
    N.clear_caches()
    assert len(vectors) == 3774
    return vectors


def coefficients():
    v = basis()
    coeff = [[0] * len(v) for j in range(5)]
    with Path(__file__).with_name("primitive.tsv").open() as f:
        rows = csv.reader(f, delimiter="\t")
        assert next(rows) == ["basis", "j0", "j1", "j2", "j3", "j4"]
        prev = -1
        for row in rows:
            i, *values = map(int, row)
            assert prev < i < len(v) and len(values) == 5
            prev = i
            for j, c in enumerate(values):
                coeff[j][i] = c
    print(
        "basis",
        len(v),
        "denominator",
        DEN,
        "nonzero entries",
        sum(bool(c) for t in coeff for c in t),
    )
    for t in coeff:
        yield N.plin(list(zip(t, v)))


def check_extension(p, n):
    # At the first possible excitation for this binomial coefficient, check
    # the Weyl sign, the flavour and jet weights, and polynomial extension in f.
    parts = defaultdict(dict)
    for m, c in p.items():
        k = 10 + 2 * n - len(m)
        assert k >= 0
        assert band.weight(m) == (0, -2, 0)
        assert tuple(sum(1 - ((N.LJ[x] >> i) & 1) for x in m) for i in range(3)) == (
            4,
            4,
            2,
        )
        assert sum(N.LP[x] for x in m) == sum(N.LQ[x] for x in m) == 1
        assert all(not (N.LP[x] and N.LQ[x]) for x in m)
        s, r = band.weyl(m, k)
        assert p[r] == s * c
        parts[k][m] = c
    for op in (N.D_12, N.D_23, N.D_R):
        assert not N.apply(op, p)
        N.clear_caches()
    for k, v in parts.items():
        for _ in range(k + 1):
            v = N.apply(N.D_E, v)
            if not v:
                break
        assert not v
        N.clear_caches()


def accumulate(out, p, factor=1):
    for m, c in p.items():
        N.padd(out, m, factor * c)


def differential(p, n):
    # Twice the restricted differential at n. Differentiate all other letters
    # first. In particular [c_+,f] in Q0(f_+) must be restricted again.
    out = {}
    for i, (m, c) in enumerate(p.items()):
        accumulate(out, restrict(N.q0_mono(m)), 2 * c)
        if i % 256 == 0:
            N._Q0M.clear()
    N.clear_caches()
    for off, op in ((-1, N.D_E), (1, N.D_F)):
        term = N.apply(op, p)
        N.clear_caches()
        accumulate(out, N.pmul(N.q0_letter(cartan + off, True), term), -off)
    radial = {m: 2 * (10 + 2 * n - len(m)) * c for m, c in p.items()}
    accumulate(out, N.pmul(N.q0_letter(cartan, True), radial))
    return out


def samples():
    # For fixed u, (Q1(S^k u) at h)/4^k has degree <=2 in k.
    for p in (base, middle, top):
        v = three(p)
        values = []
        for k in range(3):
            out = {}
            for m, c in v.items():
                accumulate(out, restrict(N.qn_mono(m, 1)), F(c, 4**k))
                N._QNM.clear()
            values.append(out)
            v = N.pmul(v, square)
        yield values


def source(tables, n):
    terms = []
    for values, c, k in zip(
        tables, (1, F(n, 4), F(n * (2 * n + 1), 12)), (n, n - 1, n - 1)
    ):
        lagrange = (F((k - 1) * (k - 2), 2), k * (2 - k), F(k * (k - 1), 2))
        terms.extend((c * q, v) for q, v in zip(lagrange, values))
    p = N.plin(terms)
    if n == 1:
        assert p == N.plin([(F(1, 4), restrict(N.Qn(three(primary_at(n)), 1)))])
        N.clear_caches()
    for _ in range(2):
        p = N.pmul(restrict(graviton(2)), p)
    return p


def algebra():
    # Check the anticommutator including the scalar shift on all seven subsets.
    for i, j in product(range(3), repeat=2):
        for u in range(1, 8):
            p = {(N.lid(u, 0, 0, 0),): 1}
            result = N.plin(
                [(1, lower(translate(p, j), i)), (1, translate(lower(p, i), j))]
            )
            target = N.plin([(N.pc(u) if i == j else 0, p)])
            if u & (1 << i):
                rem = u ^ (1 << i)
                sign = N.tsgn(1 << i, rem) * N.tsgn(1 << j, rem)
                if sign:
                    N.padd(target, (N.lid(rem | (1 << j), 0, 0, 0),), -sign)
            assert result == target
    print("odd anticommutators", 3 * 3 * 7)


def main():
    algebra()
    tables = list(samples())
    values = [source(tables, n) for n in range(1, 6)]
    carry = {}
    print("j, primitive monomials, twice image monomials, residual monomials")
    for j, p in enumerate(coefficients()):
        check_extension(p, j + 1)
        result = differential(p, j + 1)
        accumulate(result, carry)
        size = len(result)
        for t in range(j + 1):
            accumulate(result, values[t], -2 * DEN * (-1) ** (j - t) * comb(j, t))
        assert not result
        print(j, len(p), size, len(result), flush=True)
        carry = N.pmul(N.q0_letter(cartan, True), p)
        carry = {m: 4 * (j + 1) * c for m, c in carry.items()}
    assert not carry
    print("5 0 0", len(carry))


if __name__ == "__main__":
    main()

"""Independent exact integrations and labelled counts for diamond currents."""

from math import comb, factorial, prod, lcm
from fractions import Fraction as F
from collections import Counter
from itertools import product
import json


def patterns(n):
    # Label weight for a fixed set of r positions in this branch.
    types = []
    for r in range(1, n + 1):
        types.append((r, -r - 4, 4**r - 2**r))
        for a in range(r + 1):
            types.append((r, 2 * a - r, comb(r, a)))

    def visit(rem, start, config, poly):
        yield rem, config, poly
        for i in range(start, len(types)):
            r, L, w = types[i]
            if r > rem:
                break
            coeff = tuple(a * L + (r + 1) * b for a, b in zip(poly + (0,), (0,) + poly))
            yield from visit(rem - r, i, config + ((r, L, w),), coeff)

    yield from visit(n, 0, (), (1,))


def count(m):
    # Integrate monomials after expanding (1-z)^(2m). Clear once.
    common = lcm(*range(1, 3 * m + 2))
    q = [
        sum(
            (-1) ** j * comb(2 * m, j) * (common // (1 + i + j))
            for j in range(2 * m + 1)
        )
        for i in range(m + 1)
    ]
    tot = 0
    van = 0
    num = 0
    patterns_zero = []
    for d, row, poly in patterns(m):
        num += 1
        l = len(row)
        mult = (
            factorial(m) ** 2
            * prod(w for _, _, w in row)
            // (
                factorial(m - l)
                * factorial(d)
                * prod(factorial(r) for r, _, _ in row)
                * prod(factorial(k) for k in Counter(row).values())
            )
        )
        tot += mult
        if not sum(a * b for a, b in zip(poly, q[m - l :])):
            van += mult
            patterns_zero.append(
                dict(direct=d, local=[(r, L) for r, L, _ in row], ordered=mult)
            )
    assert tot == (4 * m + 1) ** m
    return dict(m=m, classes=num, all_words=tot, zero=van, patterns=patterns_zero)


def permanent(m, words):
    # Direct slot expansion. A slot either gets its own t, or shares the sum over t.
    # Keep the p and s monomial exponents until after all slot choices are made.
    d = m - sum(map(len, words))
    assert d >= 0
    out = Counter()
    choices = []
    for i, W in enumerate(words):
        for edge in W:
            # (global, p exp, 1-p exp, s exp, coefficient)
            if edge == "a":
                terms = [(1, 0, 1, 0, 1), (0, 0, 1, 0, 1), (0, 0, 1, 1, -1)]
            elif edge == "b":
                terms = [(1, 1, 0, 0, 1), (0, 1, 0, 1, -1), (0, 0, 1, 0, -1)]
            else:
                assert edge == "c"
                terms = [(1, 0, 0, 0, 1), (0, 0, 0, 1, -1)]
            choices.append([(i, *term) for term in terms])
    for assignment in product(*choices):
        glob = [0] * m
        loc = [0] * m
        pp = [0] * m
        qq = [1] * m
        ss = [0] * m
        sign = (-1) ** m
        for i, g, p, q, s, v in assignment:
            loc[i] += 1 - g
            if loc[i] > 1:
                break
            glob[i] += g
            pp[i] += p
            qq[i] += q
            ss[i] += s
            sign *= v
        else:
            k = d + sum(glob)
            numerator = sign * factorial(k) * factorial(d + 1) * 2**m
            denominator = factorial(2 * m + k + 1) * 3**m
            for j in range(m):
                numerator *= (
                    factorial(glob[j] + 1) * factorial(pp[j]) * factorial(qq[j])
                )
                denominator *= factorial(pp[j] + qq[j] + 1) * (2 - loc[j] + ss[j])
            out[m - k] += F(numerator, denominator)
    return {str(k): str(out[k]) for k in sorted(out)}


def reduced_pairs():
    # Clear denominators of the two-root expectation.
    import sympy as S

    a, c, m, k = S.symbols("a c m k")
    left = 3 * a + 1
    right = 3 * c - 1
    expectation = S.expand(
        m * (m - 1) * left * right
        - (m - 1) * (3 * m + 1) * (a * right + c * left)
        + 3 * m * (3 * m + 1) * a * c
    )
    polynomial = k**2 + (6 * a * c + a - c - 1) * k - 12 * a * c
    assert S.expand(expectation.subs(m, k + a - c + 6 * a * c) + polynomial) == 0
    assert S.expand(polynomial.subs(k, 2)) == 2 * (a + 1 - c)
    family = 6 * a * (a + 1) + 1
    assert S.expand(expectation.subs({c: a + 1, m: family})) == 0
    tested = 0
    for i in range(1, 101):
        blocks = 6 * i * (i + 1) + 1
        for l, r in product(range(1, 20, 2), repeat=2):
            if l * (3 * i + 1) + r * (3 * i + 2) - 2 > blocks:
                continue
            A, B = l * i, l * (3 * i + 1)
            C, D = r * (i + 1), r * (3 * i + 2)
            assert not (
                blocks * (blocks - 1) * B * D
                - (blocks - 1) * (3 * blocks + 1) * (A * D + C * B)
                + 3 * blocks * (3 * blocks + 1) * A * C
            )
            tested += 1
    return dict(family=str(family), scaled_tests=tested)


def main():
    results = [count(m) for m in range(1, 17)]
    assert all(not row["zero"] for row in results if row["m"] not in (13, 16))
    assert results[-1]["patterns"] == [
        dict(direct=0, local=[(1, -1), (6, -2), (9, 1)], ordered=508540032000)
    ]
    hits = results[12]["patterns"]
    assert hits and all(
        [a for a in p["local"] if a[1]] == [(3, -1), (4, -2)] for p in hits
    )
    check = {}
    for words in [
        ("acc", "accc"),
        ("acc", "accc", "ac"),
        ("acc", "aacc"),
        ("acc", "abcc"),
    ]:
        parts = permanent(13, words)
        total = sum(map(F, parts.values()))
        assert (total == 0) == (words[1] == "accc")
        check[" ".join(words)] = dict(terms=parts, total=str(total))
    print(
        json.dumps(
            dict(statistics=results, checks=check, reduced=reduced_pairs()), indent=1
        )
    )


if __name__ == "__main__":
    main()

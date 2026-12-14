"""Independent signed matrix-source Ward identity with all four auxiliary tags."""

from collections import defaultdict
from itertools import product
from math import factorial, prod
import json


class Algebra:
    def __init__(self):
        self.parity = []
        self.generators = []

    def generator(self, parity):
        i = len(self.parity)
        self.parity.append(parity)
        self.generators.append(i)
        return i

    def collect(self, terms):
        # Canonical ordered monomials. Nilpotent squares vanish before sorting.
        result = defaultdict(int)
        for word, c in terms:
            if not c:
                continue
            odds = [j for j in word if self.parity[j]]
            if len(odds) != len(set(odds)):
                continue
            inv = sum(a > b for i, a in enumerate(odds) for b in odds[i + 1 :])
            result[tuple(sorted(word))] += c * (-1) ** inv
        return {w: c for w, c in result.items() if c}

    def times(self, p, q):
        return self.collect((i + j, a * b) for i, a in p.items() for j, b in q.items())

    def sum(self, *terms):
        return self.collect((i, a * c) for c, p in terms for i, a in p.items())

    def deriv(self, p, rules):
        # Odd derivation. For an even single partial each prefix sign is +.
        def expand():
            for w, a in p.items():
                sign = 1
                for j, v in enumerate(w):
                    for m, b in rules.get(v, {}).items():
                        yield (w[:j] + m + w[j + 1 :], a * b * sign)
                    if self.parity[v]:
                        sign = -sign

        return self.collect(expand())

    def partial(self, p, v):
        if self.parity[v]:
            return self.deriv(p, {v: {(): 1}})
        return self.collect(
            (w[: w.index(v)] + w[w.index(v) + 1 :], c * w.count(v))
            for w, c in p.items()
            if v in w
        )


def ward(n, k):
    alg = Algebra()
    colors = range(n)
    tags = range(2 * k)

    def parity(a):
        return a // k

    c = {(i, j): alg.generator(1) for i, j in product(colors, repeat=2)}
    x = {
        (a, b): alg.generator(1 ^ parity(a) ^ parity(b))
        for a, b in product(tags, repeat=2)
    }
    p = {(a, i): alg.generator(1 ^ parity(a)) for a, i in product(tags, colors)}
    b = {(a, i): alg.generator(parity(a)) for a, i in product(tags, colors)}
    # Direct block-matrix differential, with odd coefficients on the diagonal.
    rules = {
        c[i, j]: alg.collect(((c[i, l], c[l, j]), 1) for l in colors) for i, j in c
    }
    for a, d in x:
        rules[x[a, d]] = alg.collect(
            (
                (x[a, j], x[j, d]),
                -1 if parity(a) != parity(d) and parity(a) != parity(j) else 1,
            )
            for j in tags
        )
    assert all(alg.deriv(row, rules) == {} for row in rules.values())
    anomaly = alg.collect(((x[a, a],), n * (-1) ** parity(a)) for a in tags)
    assert not alg.deriv(anomaly, rules)
    assert not alg.times(anomaly, anomaly)
    ghost = alg.collect(
        ((c[i, j], b[a, i], p[a, j]), (-1) ** parity(a)) for i, j in c for a in tags
    )
    source = alg.collect(
        ((x[a, d], b[d, i], p[a, i]), -1 if a < k and d < k else 1)
        for a, d in x
        for i in colors
    )
    action = alg.sum((1, ghost), (1, source))

    def delta(polynomial):
        return alg.sum(
            *((1, alg.partial(alg.partial(polynomial, p[a, i]), b[a, i])) for a, i in p)
        )

    def bracket(left, right):
        return alg.sum(
            *(
                (1, alg.times(alg.partial(left, p[a, i]), alg.partial(right, b[a, i])))
                for a, i in p
            )
        )

    assert not delta(ghost)
    assert delta(action) == anomaly
    cg = bracket(ghost, ghost)
    cs = bracket(source, source)
    cross = bracket(source, ghost)
    assert not alg.sum((1, cross), (1, bracket(ghost, source)))
    assert not alg.sum((1, alg.deriv(ghost, rules)), (1, cg))
    assert not alg.sum((1, alg.deriv(source, rules)), (1, cs))
    # Direct uncontracted square test on the small matrices. No use of the
    # second-order product rule in this branch.
    square_terms = None
    if max(n, k) <= 2:
        square = alg.times(action, action)
        square_terms = len(square)
        assert not alg.sum(
            (2, alg.deriv(action, rules)),
            (1, delta(square)),
            (-2, alg.times(anomaly, action)),
        )
    return dict(
        N=n,
        k=k,
        ghost_generators=len(rules),
        cubic_terms=len(action),
        ghost_curvature=len(cg),
        auxiliary_curvature=len(cs),
        mixed_half=len(cross),
        square_terms=square_terms,
    )


def mass_integral(n, k):
    # Each row of the mass is used once by the top Berezin coefficient.
    # Our convention for the measure is integral of product(bar_ia psi_ia)=1.
    alg = Algebra()
    pairs = {
        (i, j): (alg.generator(1), alg.generator(1))
        for i, j in product(range(n), range(k))
    }
    integrand = {(): 1}
    for i, j in pairs:
        row = alg.collect(
            ((pairs[i, j][0], pairs[i, l][1]), (l + 1) ** j) for l in range(k)
        )
        integrand = alg.times(integrand, row)
    vandermonde = prod(factorial(i) for i in range(1, k))
    assert integrand == {tuple(alg.generators): vandermonde**n}
    return [n, k, vandermonde**n]


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                full_tag_ward=[ward(n, k) for n, k in product(range(1, 5), repeat=2)],
                mass=[
                    mass_integral(n, k) for n, k in product(range(1, 5), range(1, 7))
                ],
            ),
            indent=2,
            sort_keys=True,
        )
    )

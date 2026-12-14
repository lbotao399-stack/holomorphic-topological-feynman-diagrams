"""Independent normal-action and both-variable regular-jet exclusion tests."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod
import json

R = range(3)


def sign(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


def powers(n):
    for i in range(n + 1):
        for j in range(n + 1 - i):
            yield (i, j, n - i - j)


def unit(i):
    return tuple(int(i == j) for j in R)


def add(x, y, scale=1):
    return tuple(a + scale * b for a, b in zip(x, y))


def exterior(r):
    return combinations(R, r)


def inc(dst, src, scale=1):
    for k, v in src.items():
        dst[k] += v * scale


def sl3():
    for i, j in permutations(R, 2):
        yield ((i, j, 1),)
    for i in range(2):
        yield ((i, i, 1), (i + 1, i + 1, -1))


def nonzero(c):
    return {a: b for a, b in c.items() if b}


def vary(word, i, j):
    if j in word:
        w = tuple(i if k == j else k for k in word)
        if len(set(w)) == len(w):
            yield tuple(sorted(w)), sign(w)


def field():
    # Index k on eta, ordered exterior word, kind, letter index.
    for r in (1, 2, 3):
        for word in exterior(r):
            if r == 1:
                kind, t, c = "gamma", word[0], 1
            elif r == 2:
                (t,) = set(R) - set(word)
                kind, c = "beta", -sign((*word, t))
            else:
                kind, t, c = "top", 0, 1
            for b, k in enumerate(word):
                yield (k, word[:b] + word[b + 1 :], kind, t), (-1) ** b * c


def colours():
    terms = list(field())
    for A in sl3():
        form, states = Counter(), Counter()
        for (k, word, kind, t), v in terms:
            for i, j, s in A:
                if i == k:
                    form[j, word, kind, t] += s * v
                for w, z in vary(word, j, i):
                    form[k, w, kind, t] += s * v * z
                if kind == "gamma" and t == j:
                    states[k, word, kind, i] += s * v
                if kind == "beta" and t == i:
                    states[k, word, kind, j] -= s * v
        assert nonzero(form) == nonzero(states)
    # Collect the degree-one exterior coefficients of the actual quadratic.
    G = {(i, j): Counter() for i, j in product(R, repeat=2)}
    for ((k, w, h, i), a), ((l, u, g, j), b) in product(terms, repeat=2):
        if h == "gamma" and g == "beta":
            G[i, j][u, add(unit(k), unit(l))] += 2 * a * b
    for (i, j), a in G.items():
        for (k, l), b in G.items():
            value = sum(
                v * b[key] * prod(map(factorial, key[1])) for key, v in a.items()
            )
            assert value == 4 * (3 * int(i == k and j == l) - int(i == j and k == l))
    return dict(field_terms=len(terms), actions=8, raw_quadratic_pairings=81)


def laurent(limit):
    # Apply -w_j partial_i to the ordinary Laurent monomial, then compare
    # its coefficient with the factorial pairing on differential labels.
    n = 0
    for p in range(2, limit + 1):
        for a in powers(p):
            t = prod(map(factorial, a))
            for A in sl3():
                residue, labels = Counter(), Counter()
                for i, j, s in A:
                    b = add(add(a, unit(i)), unit(j), -1)
                    if min(b) >= 0:
                        residue[b] += s * t * (a[i] + 1)
                        labels[b] += s * a[j] * prod(map(factorial, b))
                assert nonzero(residue) == nonzero(labels)
                n += 1
    return n


def weight(a):
    return (a[0] - a[2], a[1] - a[2])


@lru_cache(None)
def alternant(a, b):
    # Multiply the character by the Weyl denominator.
    t = (a + b + 2, b + 1, 0)
    return {weight(tuple(t[i] for i in p)): sign(p) for p in permutations(R)}


def character(weights, types):
    lhs, rhs = Counter(), Counter()
    for k, v in weights.items():
        for b, s in alternant(0, 0).items():
            lhs[add(k, b)] += s * v
    for a, b in types:
        if min(a, b) >= 0:
            inc(rhs, alternant(a, b))
    assert nonzero(lhs) == nonzero(rhs)


def regular_bound(limit):
    regular = closed = 0
    modules = []
    for p in range(limit + 1):
        for r in range(4):
            weights = Counter()
            for e in exterior(r):
                v = tuple(int(i in e) for i in R)
                for a in powers(p):
                    weights[weight(add(v, a, -1))] += 1
            if r in (0, 3):
                types = [(0, p)]
            elif r == 1:
                types = [(1, p), (0, p - 1)]
            else:
                types = [(0, p + 1), (1, p - 1)]
            character(weights, types)
            assert all(a <= 1 for a, _ in types)
            regular += 1
        if p >= 2:
            # d : theta-degree one -> theta-degree zero is onto,
            # separately for every weight. Keep the kernel character.
            a = Counter(weight(t) for t in powers(p))
            b = Counter(weight(add(t, unit(j))) for t in powers(p) for j in R)
            b.subtract(weight(t) for t in powers(p + 1))
            assert min(b.values()) >= 0 and sum(b.values()) == p * (p + 2)
            character(a, [(p, 0)])
            character(b, [(p - 1, 1)])
            # At a fixed total weight in exterior degree two, the differential
            # is the incidence matrix of the complete graph on occupied indices.
            c = Counter()
            for t in powers(p + 2):
                k = sum(int(v > 0) for v in t)
                c[weight(t)] += k * (k - 1) // 2 - (k - 1)
            character(c, [(p - 1, 0)])
            closed += 3
            modules.append(((p, 0), a))
            if p >= 3:
                modules.extend([((p - 1, 1), b), ((p - 1, 0), c)])
    tests = 0
    for (t, _), (_, v) in product(modules, repeat=2):
        # Coefficient of the dominant denominator exponent in the
        # product of two characters times the Weyl denominator.
        mul = sum(s * v[add((2, 1), k, -1)] for k, s in alternant(*t).items())
        assert mul == 0
        tests += 1
    return dict(
        regular=regular,
        closed=closed,
        input_summands=len(modules),
        pairs_without_invariants=tests,
    )


def outputs():
    # At positive order the trilinear ceiling is at most eight.
    slots = [
        (r, b, k)
        for r, b, k in product(range(6), range(6), range(5))
        if b + 2 * k >= 2 and r + b + 2 * k <= 8
    ]
    tested = Counter()
    for z in range(3):
        for rank in range(5):
            tester = (4 - rank, 5 - z, 0)
            for a, b in product(slots, repeat=2):
                inputs = (a, b, tester)
                val = sum(r + q + 2 * k for r, q, k in inputs)
                if val > 8:
                    continue
                assert sum(r for r, q, k in inputs) <= 1
                assert all(r + k < 4 for r, q, k in inputs)
                for n in range(1, (10 - val) // 2 + 1):
                    tested[z, n] += 1
    return [
        dict(barred=z, order=n, vanishing=number)
        for (z, n), number in sorted(tested.items())
    ]


def shifts(limit):
    # Use the cyclic permutation on the first m coordinates and zero elsewhere.
    # tr(E_ij X^a) is a matrix entry. The inverse metric pairs E_ij with E_ji.
    # The remaining Cartan entries give zero on all these powers.
    tests = 0
    for p, q in product(range(2, limit + 1), repeat=2):
        m = p + q - 2
        for N in (m, m + 3):

            def trace(i, j, k):
                return int(i < m and j < m and (i + k) % m == j)

            assert all(not sum(trace(i, i, k) for i in range(N)) for k in range(1, m))
            c = -p * sum(
                trace(i, j, p - 1) * trace(j, i, q - 1)
                for i in range(N)
                for j in range(N)
                if i != j
            )
            assert c == -p * m
            tests += 1
    return tests


def dual_test(limit):
    # Integrate the final divergence by parts onto w1^(p-1) w2^(q-1).
    # A monomial coefficient in the regular input must make the
    # resulting weight equal to the derivative order on U.
    pairs = hits = 0
    for p, q in product(range(2, limit + 1), repeat=2):
        test = (p - 1, q - 1, 0)
        vec = []
        for i in R:
            if test[i]:
                after = add(test, unit(i), -1)
                power = add((p, 0, 0), after, -1)
                if min(power) >= 0:
                    vec.append((i, power))
        assert vec == ([(1, (1, 0, 0))] if q == 2 else [])
        for i, a in ((1, (0, q - 1, 1)), (2, (0, q, 0))):
            if test[i]:
                power = add(a, add(test, unit(i), -1), -1)
                assert min(power) < 0
        hits += bool(vec)
        pairs += 1
    return dict(pairs=pairs, quadratic=hits, higher=pairs - hits)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                colours=colours(),
                laurent_2_to_24=laurent(24),
                characters_through_24=regular_bound(24),
                cyclic_matrix_checks_2_to_24=shifts(24),
                degree_tests=outputs(),
                residues_2_to_48=dual_test(48),
            ),
            indent=2,
        )
    )

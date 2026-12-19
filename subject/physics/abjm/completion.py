"""Level two ABJM index through x^3, refined in three charges.

One route takes constant terms of both holonomies at each flux.
The other enumerates diagonal jets and removes collision obstructions.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, combinations, permutations, product

from index import jets

BOUND = 6  # powers of sqrt(x)


def clean(c):
    return {k: v for k, v in c.items() if v}


def plus(u, v):
    return tuple(a + b for a, b in zip(u, v, strict=True))


def minus(u, v):
    return tuple(a - b for a, b in zip(u, v, strict=True))


@cache
def edge(gap):
    # k=2, sign of the flux chosen so B contributes to positive charge.
    # Output indexed by flow B minus A. Keep both SU(2) Cartans.
    terms = Counter({(0, 0, 0, 0): 1})
    for field in (-1, 1):
        for i in (-1, 1):
            for fermion in (0, 1):
                for j in range(BOUND // 4 + 1):
                    d = 1 + 2 * gap + 2 * fermion + 4 * j
                    if d > BOUND:
                        continue
                    s = -1 if fermion else 1
                    mon = (
                        d,
                        s * field,
                        s * i if field == -1 else 0,
                        s * i if field == 1 else 0,
                    )
                    nxt = Counter()
                    for key, c in terms.items():
                        for h in range(
                            1 + min((BOUND - key[0]) // d, 1 if fermion else BOUND)
                        ):
                            nxt[plus(key, tuple(h * z for z in mon))] += c * s**h
                    terms = nxt
    out = defaultdict(list)
    for (d, p, a, b), v in sorted(clean(terms).items()):
        out[p].append((d, a, b, v))
    return dict(out)


def vector(flux):
    # Unbroken Haar after using permutation symmetry of the integrand.
    n = len(flux)
    terms = Counter()
    for perm in permutations(range(n)):
        if tuple(flux[i] for i in perm) != flux:
            continue
        inv = sum(i > j for i, j in combinations(perm, 2))
        terms[0, 0, minus(perm, range(n))] += (-1) ** inv
    # All broken vector factors. Keep their number as a diagnostic.
    for i, j in permutations(range(n), 2):
        w = 2 * abs(flux[i] - flux[j])
        if not w or w > BOUND:
            continue
        shift = tuple(int(h == i) - int(h == j) for h in range(n))
        for (d, r, p), c in list(terms.items()):
            if d + w <= BOUND:
                terms[d + w, r + 1, plus(p, shift)] -= c
    return clean(terms)


def norm(row):
    return sum(map(abs, row))


def integrate(flux):
    n = len(flux)
    v = vector(flux)
    cs = tuple(2 * m for m in flux)
    out = Counter()

    @cache
    def flow(cell, left, right, cap):
        if cap < max(norm(left), norm(right)):
            return {}
        if cell == n * n:
            return {(0, 0, 0, 0): 1}
        i, j = divmod(cell, n)
        gap = abs(flux[i] - flux[j])
        table = edge(gap)
        result = Counter()
        if i == n - 1:
            options = [right[j]]
        elif j == n - 1:
            options = [left[i]]
        else:
            options = table
        for p in options:
            if j == n - 1 and left[i] != p:
                continue
            l1 = left[:i] + (left[i] - p,) + left[i + 1 :]
            r1 = right[:j] + (right[j] - p,) + right[j + 1 :]
            for d, a, b, c in table.get(p, ()):
                if d > cap:
                    break
                for (e, u, w, cross), coeff in flow(cell + 1, l1, r1, cap - d).items():
                    result[d + e, a + u, b + w, cross + d * int(gap > 0)] += c * coeff
        return clean(result)

    # Integral of v^p gives p=2m plus root shifts, opposite on the right.
    for (d, z, p), c in v.items():
        left = minus(cs, p)
        if d + norm(left) > BOUND:
            continue
        for (e, w, q), b in v.items():
            cap = BOUND - d - e
            if norm(left) > cap:
                continue
            right = plus(cs, q)
            for (g, u, y, cross), coeff in flow(0, left, right, cap).items():
                out[d + e + g, u, y, z + w, cross] += c * b * coeff
    flow.cache_clear()
    return clean(out)


def localize(n):
    result = Counter()
    arrays = list(
        m for m in combinations_with_replacement(range(-3, 4), n) if norm(m) <= 3
    )
    eligible = []
    for u, v in product(arrays, repeat=2):
        if sum(u) != sum(v):
            continue
        eps = (
            sum(abs(i - j) for i in u for j in v)
            - sum(abs(i - j) for i, j in combinations(u, 2))
            - sum(abs(i - j) for i, j in combinations(v, 2))
        )
        assert eps >= 0 and eps % 2 == 0
        if 2 * eps + 2 * max(norm(u), norm(v)) <= BOUND:
            eligible.append((u, v))
    assert eligible == [(m, m) for m in arrays]
    unit = Counter()
    monopole_modes = Counter()
    for flux in arrays:
        z = sum(flux)
        for (d, a, b, roots, cross), val in integrate(flux).items():
            result[d, z, a, b] += val
            if n >= 2 and flux == tuple([0] * (n - 1) + [1]) and d == 6:
                unit[roots, cross] += val
                if roots or cross:
                    monopole_modes[a, b, roots, cross] += val
    print("rank", n, "matched flux arrays", len(arrays))
    if n >= 2:
        assert clean(unit) == {(0, 0): 19 if n == 2 else 52, (1, 3): -8, (2, 0): 10}
        assert clean(monopole_modes) == {
            (0, b, r, cross): coeff
            for b in (-2, 0, 2)
            for r, cross, coeff in (
                (1, 3, -4 if b == 0 else -2),
                (2, 0, 4 if b == 0 else 3),
            )
        }
        print("unit flux x^3 (broken roots, unequal-flux matter degree)", clean(unit))
    return clean(result)


def diagonal(n):
    free = jets(BOUND)
    single = {}
    for d in (0, 2, 4, 6):
        signed = Counter()
        for (q, a, b, f), v in free[d].items():
            assert q % 2 == 0
            signed[-q // 2, a, b] += v * (-1) ** f
        single[d] = signed
    scalar = [mon for mon, c in single[2].items() for _ in range(c)]
    assert len(scalar) == 10
    out = Counter({(d, *mon): v for d, s in single.items() for mon, v in s.items()})
    if n >= 2:
        for i, j in combinations_with_replacement(scalar, 2):
            out[4, *plus(i, j)] += 1
        for i in scalar:
            for j, v in single[4].items():
                out[6, *plus(i, j)] += v
    if n >= 3:
        for i, j, h in combinations_with_replacement(scalar, 3):
            out[6, *plus(plus(i, j), h)] += 1

    if n >= 2:
        out[4, 0, 0, 0] += 1
        for i in scalar:
            out[6, *i] += 1 if n == 2 else 2
        for i, j in combinations([(-1, 1, 0), (-1, -1, 0), (1, 0, 1), (1, 0, -1)], 2):
            z, a, b = plus(i, j)
            out[6, z // 2, a, b] -= 1
    return clean(out)


def massless():
    free = jets(6)
    pairs = Counter()
    for d in (0, 2, 4, 6):
        for (q, _, _, f), c in free[d].items():
            if q != -2:
                continue
            for (p, _, _, g), v in free[6 - d].items():
                if p == 0:
                    pairs[f ^ g] += c * v
    assert pairs == {0: 79, 1: 60}
    assert pairs[0] + 15 - 93 == 1 and pairs[1] - 57 == 3
    print("rank two, charge one, massless (1,0) even odd", pairs[0], pairs[1])


def main():
    massless()
    for n in range(1, 4):
        index = localize(n)
        pred = diagonal(n)
        assert index == pred, [
            (k, v, pred.get(k)) for k, v in index.items() if pred.get(k) != v
        ]
        print("refined nonzero terms", len(index))
        totals = []
        for d in range(0, BOUND + 1, 2):
            row = [
                sum(c for (e, t, a, b), c in index.items() if e == d and t == z)
                for z in range(-d // 2, d // 2 + 1)
            ]
            totals.append(sum(row))
            print("x^%d" % (d // 2), "charges", *row, "total", totals[-1])
        assert (
            tuple(totals)
            == [(1, 10, 19, 26), (1, 10, 75, 220), (1, 10, 75, 450)][n - 1]
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    main()

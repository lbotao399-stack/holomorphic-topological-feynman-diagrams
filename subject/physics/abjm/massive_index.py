"""Two U(2) factors. Exact, unrefined in flavour, resolved in both fluxes.

Expand the localized vector and matter determinants. Include unequal fluxes,
nonzero harmonics, both signs of the fermion letters and the unbroken Haar
measure. No selection by scalar dressing or by the conifold F-terms.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb


def energy(left, right):
    return (
        sum(abs(i - j) for i in left for j in right)
        - abs(left[0] - left[1])
        - abs(right[0] - right[1])
    )


@lru_cache(None)
def pair(gap, bound):
    # One orientation, two scalar and two conjugate-fermion species.
    # The polynomial variable has degree one at x^(1/2).
    oriented = {(0, 0): 1}
    for w in range(1 + 2 * gap, bound + 1, 2):
        fermion = (w - 1 - 2 * gap) % 4 == 2
        following = Counter()
        for (n, d), v in oriented.items():
            cap = (bound - d) // w
            for p in range(1 + min(cap, 2 if fermion else cap)):
                factor = (-1) ** p * comb(2, p) if fermion else p + 1
                following[n + p, d + p * w] += factor * v
        oriented = following
    result = defaultdict(Counter)
    for (p, d), a in oriented.items():
        for (q, e), b in oriented.items():
            if d + e <= bound:
                result[p - q][d + e] += a * b
    return {
        k: tuple((d, v) for d, v in sorted(t.items()) if v) for k, t in result.items()
    }


def vector(flux):
    gap = abs(flux[0] - flux[1])
    # (1-t^(2*gap) z1/z2)(1-t^(2*gap) z2/z1)
    return ((0, 0, 1), (0, 4 * gap, 1), (1, 2 * gap, -1), (-1, 2 * gap, -1))


def fixed(k1, k2, left, right, bound):
    bare = 2 * energy(left, right)
    assert bare >= 0
    if bare > bound:
        return Counter()
    table = [pair(abs(x - y), bound) for x in left for y in right]
    out = Counter()
    for (i, d, a), (j, e, b) in product(vector(left), vector(right)):
        base = bare + d + e
        if base > bound:
            continue
        l0, l1 = k1 * left[0] - i, k1 * left[1] + i
        r0, r1 = -k2 * right[0] + j, -k2 * right[1] - j
        assert l0 + l1 == r0 + r1
        for p in table[0]:
            flows = (p, l0 - p, r0 - p, l1 - r0 + p)
            if base + sum(map(abs, flows)) > bound:
                continue
            parts = {base: a * b}
            for series, flow in zip(table, flows, strict=True):
                new = Counter()
                for u, v in parts.items():
                    for w, c in series.get(flow, ()):
                        if w + u > bound:
                            break
                        new[u + w] += v * c
                parts = new
                if not parts:
                    break
            out.update(parts)
    weyl = (1 + (left[0] == left[1])) * (1 + (right[0] == right[1]))
    assert all(v % weyl == 0 for v in out.values())
    return Counter({d: v // weyl for d, v in out.items() if v})


def fluxes(k, bound):
    cap = 2 * bound // abs(k)
    for m in combinations_with_replacement(range(-cap, cap + 1), 2):
        norm = abs(k) * sum(map(abs, m))
        if norm <= 2 * bound:
            yield m, norm


def integrate(k1, k2, bound):
    answer = defaultdict(Counter)
    nonzero = defaultdict(list)
    candidates = 0
    for (u, i), (v, j) in product(fluxes(k1, bound), fluxes(k2, bound)):
        charges = sum(u), sum(v)
        if k1 * charges[0] + k2 * charges[1]:
            continue
        if i + j > 2 * (bound - 2 * energy(u, v)):
            continue
        candidates += 1
        result = fixed(k1, k2, u, v, bound)
        if result:
            answer[charges].update(result)
            nonzero[charges].append((u, v, result))
    total = Counter()
    for key, series in sorted(answer.items()):
        total.update(series)
        assert series == answer[tuple(-q for q in key)]
    print(
        "levels",
        k1,
        k2,
        "Weyl pairs within bound",
        candidates,
        "total, powers of sqrt(x)",
        *[total[i] for i in range(bound + 1)],
    )
    for key, series in sorted(answer.items()):
        if key[0] >= 0:
            print(
                "  charges",
                key,
                "index",
                dict(sorted((d, v) for d, v in series.items() if v)),
            )
    return total, nonzero


def test():
    # Belin, Singh, Vadala and Zaffaroni (5.2), dimensions at unit fugacities.
    t, _ = integrate(2, -2, 8)
    assert [t[i] for i in range(7)] == [
        1,
        0,
        10,
        0,
        2 * 35 + 20 - 15,
        0,
        2 * 84 + 140 + 126 + 10 + 6 - 2 * 70 - 64 - 10 - 10 - 6,
    ]
    for h, bound in ((1, 16), (2, 12), (-1, 12)):
        _, sectors = integrate(2 * h, -h, bound)
        for d in range(1, 1 + bound // (2 + 2 * abs(h))):
            for m in (-d, d):
                leading = (2 + 2 * abs(h)) * d
                hits = [
                    (u, v, c[w])
                    for u, v, c in sectors[m, 2 * m]
                    for w in c
                    if w <= leading and c[w]
                ]
                assert hits == [(tuple(sorted((0, m))), (m, m), 1)]
    # Control with no consecutive level ratio.
    _, sectors = integrate(3, -1, 14)
    assert all(w > 2 * 2 + 3 for _, _, c in sectors[1, 3] for w in c)
    print(
        "ABJM (5.2), charged leading terms, Weyl division and charge conjugation passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    test()

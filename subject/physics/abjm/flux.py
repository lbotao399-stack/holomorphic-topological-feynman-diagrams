"""Finite-rank flux sums, including the rectangular residual theory."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product


def mul(a, b, bound):
    out = Counter()
    for (d, n), x in a.items():
        for (e, m), y in b.items():
            if d + e <= bound:
                out[d + e, n + m] += x * y
    return out


def monomials(bound):
    for d in range(bound + 1):
        for a in range(d + 1):
            for i, j in product(range(a + 1), range(d - a + 1)):
                yield d, 2 * i - a, 2 * j - (d - a), 2 * a - d


def orbit(rank, k, bound):
    # Direct multiset enumeration on C^4/Z_|k|, refined in both Cartans.
    words = [(d, x, y, b // k) for d, x, y, b in monomials(bound) if b % k == 0]
    out = Counter()

    def next_word(left, start, w, u, v, t):
        if not left:
            out[w, u, v, t] += 1
            return
        for i in range(start, len(words)):
            d, x, y, m = words[i]
            if w + d > bound:
                break
            next_word(left - 1, i, w + d, u + x, v + y, t + m)

    next_word(rank, 0, 0, 0, 0, 0)
    return out


@lru_cache(None)
def conifold(rank, charge, bound):
    # Symmetric powers by Newton's recurrence at fixed baryon number.
    if not rank:
        return Counter({(0, 0, 0): 1})
    out = Counter()
    for length in range(1, rank + 1):
        remainder = conifold(rank - length, charge, bound)
        for d, x, y, b in monomials(bound // length):
            if b != charge:
                continue
            for (e, u, v), c in remainder.items():
                if e + d * length <= bound:
                    out[e + d * length, u + x * length, v + y * length] += c
    assert all(v % rank == 0 for v in out.values())
    return Counter({w: v // rank for w, v in out.items()})


def energy(u, v):
    def within(f):
        return sum(abs(x - y) for j, x in enumerate(f) for y in f[:j])

    return sum(abs(x - y) for x in u for y in v) - within(u) - within(v)


def paired(left, right, k, bound):
    cap = bound // abs(k)
    out = Counter()
    for flux in combinations_with_replacement(range(-cap, cap + 1), min(left, right)):
        if sum(map(abs, flux)) > cap:
            continue
        assert (
            energy(flux + (0,) * (left - len(flux)), flux + (0,) * (right - len(flux)))
            == 0
        )
        terms = Counter({(0, 0, 0): 1})
        for m, r in Counter(flux).items():
            nxt = Counter()
            for (d, x, y), v in conifold(r, m * k, bound).items():
                for (e, a, b), c in terms.items():
                    if d + e <= bound:
                        nxt[d + e, x + a, y + b] += c * v
            terms = nxt
        for (d, x, y), v in terms.items():
            out[d, x, y, sum(flux)] += v
    return out


@lru_cache(None)
def mesons(rank, bound):
    out = Counter()
    for (d, _, _), v in conifold(rank, 0, bound).items():
        out[d, 0] += v
    return out


def massive_direct(left, right, ell, h, bound):
    # Enumerate signed nonzero block values with repetition. Compute
    # the energy from all individual colours, prior to grouping it.
    D = left - right + abs(h) * ell * (ell + 1) // 2
    assert D >= 0
    cap = bound // (2 * (1 + D))
    out = Counter()
    for s in range(1 + min(left // ell, right // (ell + 1))):
        l0, r0 = left - ell * s, right - (ell + 1) * s
        for values in combinations_with_replacement(
            [m for m in range(-cap, cap + 1) if m], s
        ):
            u = values * ell + (0,) * l0
            v = values * (ell + 1) + (0,) * r0
            assert (ell + 1) * sum(u) == ell * sum(v)
            degree = 2 * energy(u, v) + abs(h) * ell * (ell + 1) * sum(map(abs, values))
            assert degree >= 2 * (1 + D) * sum(map(abs, values))
            if degree <= bound:
                for (e, _), c in mesons(min(l0, r0), bound).items():
                    if e + degree <= bound:
                        out[e + degree, sum(values)] += c
    return out


def profile(a, D, sign, bound):
    out = Counter({(2 * a * (a + D), sign * a): 1})
    for j in range(1, a + 1):
        w = 2 * j * (j + D)
        series = {(n * w, n * j * sign): 1 for n in range(bound // w + 1)}
        out = mul(out, series, bound)
    return out


def massive_closed(left, right, ell, h, bound):
    D = left - right + abs(h) * ell * (ell + 1) // 2
    assert D >= 0
    out = Counter()
    for s in range(1 + min(left // ell, right // (ell + 1))):
        r = min(left - ell * s, right - (ell + 1) * s)
        for a in range(s + 1):
            f = mul(profile(a, D, 1, bound), profile(s - a, D, -1, bound), bound)
            out.update(mul(f, mesons(r, bound), bound))
    return out


def test():
    for left, right, k in [(2, 2, 2), (2, 3, -2), (3, 3, 1), (4, 2, 3), (4, 4, 4)]:
        actual = paired(left, right, k, 10)
        assert actual == orbit(min(left, right), k, 10)
        by_power = Counter()
        for (d, _, _, _), v in actual.items():
            by_power[d] += v
        print(
            "ABJ(M)",
            (left, right, k),
            "refined",
            len(actual),
            "2R=0..10",
            *[by_power[d] for d in range(11)],
        )
        if k == 2:
            assert (by_power[2], by_power[4], by_power[6]) == (10, 90, 434)
    for left, right, ell, h in [
        (1, 2, 1, 1),
        (2, 2, 1, 1),
        (3, 4, 1, 1),
        (5, 6, 1, -1),
        (8, 8, 1, 1),
        (6, 9, 2, 1),
        (8, 9, 2, -2),
        (3, 4, 3, 1),
    ]:
        bound = 24
        actual = massive_direct(left, right, ell, h, bound)
        assert actual == massive_closed(left, right, ell, h, bound)
        hits = sorted((d, v) for (d, m), v in actual.items() if m == 1)
        assert hits and hits[0] == (
            2 * (1 + left - right) + abs(h) * ell * (ell + 1),
            1,
        )
        print(
            "massive",
            (left, right, h * (ell + 1), -h * ell),
            "through 2R",
            bound,
            "weights",
            len(actual),
            "charge +1 starts",
            hits[0],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    test()

"""Exact mixed auxiliary transport at R equal to the number of closed labels."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, prod
import json


def sign(xs):
    return (-1) ** sum(a > b for a, b in combinations(xs, 2))


def add(out, key, v):
    if len(set(key[:3])) < 3:
        return
    out[tuple(sorted(key[:3])) + tuple(key[3:])] += v * sign(key[:3])


def combine(terms):
    out = defaultdict(int)
    for c, d in terms:
        for key, v in d.items():
            out[key] += v * c
    return {k: v for k, v in out.items() if v}


def linear(func, d):
    return combine((v, func(k)) for k, v in d.items())


def shifted(key, source, normal, power):
    # Differentiate exp(k.y) z^power, at z=1.
    choices = [[i] if i != source else [i, normal] for i in key]
    for new in product(*choices):
        yield new, prod(power - j for j in range(new.count(normal) - key.count(normal)))


def basis(n, m):
    for det in combinations(range(n + 2), 3):
        for pairs in product(range(n + 2), repeat=m):
            yield det + pairs


def check_space(n):
    e = n + 1  # first n indices closed, n first gauge, n+1 normal

    @lru_cache(None)
    def exchange(key):
        # p_B = -sum(k) - partial on the coefficient.
        out = defaultdict(int)
        for alt in product(*[range(e + 1) if i == n else [i] for i in key]):
            a = key.count(e)
            j = alt.count(e) - a
            add(out, alt, (-1) ** key.count(n) * prod(-a - i for i in range(j)))
        return out

    def alternate(key):
        m = len(key) - 3
        out = defaultdict(int)
        for vec, sc in product(permutations(range(m)), permutations(range(m, n))):
            perm = vec + sc + (n, e)
            places = tuple(range(3)) + tuple(3 + vec.index(i) for i in range(m))
            add(out, tuple(perm[key[j]] for j in places), sign(vec))
        if key != min(out) or not out[key]:
            return {}
        return combine([(1, out), (-1, linear(exchange, out))])

    @lru_cache(None)
    def differential(key):
        # Insert delta at the first scalar slot. Alternate the new vector.
        m = len(key) - 3
        out = defaultdict(int)
        for i in range(m + 1):
            perm = (
                tuple(j for j in range(m + 1) if j != i)
                + (i,)
                + tuple(range(m + 1, e + 1))
            )
            mapped = tuple(perm[k] for k in key)
            at = 3 + i
            add(out, mapped[:at] + (i,) + mapped[at:], (-1) ** i)
            for kk, v in shifted(mapped, i, e, -1):
                add(out, kk[:at] + (e,) + kk[at:], -2 * (-1) ** i * v)
        return out

    @lru_cache(None)
    def pull(key):
        # Each jet slot chooses momentum, normal, or the Kronecker
        # derivative of the vector transformation, respectively.
        m = len(key) - 3
        out = defaultdict(int)
        for flags in product(
            *[range(3) if i < m else range(2) if i < e else [1] for i in key]
        ):
            arrow = {j: 3 + key[j] for j, f in enumerate(flags) if f == 2}
            if len(set(arrow.values())) != len(arrow):
                continue
            coeff = (-1) ** (len(arrow) + key.count(e))
            for i in set(key) - {e}:
                retained = sum(j == i and f == 0 for j, f in zip(key, flags))
                lost = sum(j == i and f == 1 for j, f in zip(key, flags))
                coeff *= prod(retained - (i < m) + r for r in range(lost))
            if not coeff:
                continue
            normalized = []
            sinks = frozenset(arrow.values())
            for j in range(len(key)):
                if j in sinks:
                    normalized.append(e)
                    continue
                while j in arrow:
                    j = arrow.pop(j)
                normalized.append(e if flags[j] == 1 else key[j])
            while arrow:
                j = next(iter(arrow))
                coeff *= 3
                while j in arrow:
                    j = arrow.pop(j)
            add(out, tuple(normalized), coeff)
        return out

    @lru_cache(None)
    def polynomial(key):
        # Components of arbitrary momentum and vector labels at z=1.
        out = defaultdict(int)
        for det, axes in product(
            permutations(range(3)), product(range(3), repeat=len(key) - 3)
        ):
            slots = tuple(zip(key, det + axes))
            if any(i == e and j != 0 for i, j in slots):
                continue
            out[axes, tuple(sorted(3 * i + j for i, j in slots if i != e))] += sign(det)
        return out

    def equal(d1, d2):
        return not linear(polynomial, combine([(1, d1), (-1, d2)]))

    def extend(echelon, vec):
        row = linear(polynomial, vec)
        while row:
            j = min(row)
            if j not in echelon:
                echelon[j] = row
                return True
            a, b = echelon[j][j], row[j]
            g = gcd(a, b)
            row = combine([(a // g, row), (-b // g, echelon[j])])
        return False

    def pivots(m):
        rows = {}
        for key in basis(n, m):
            v = alternate(key)
            if extend(rows, v):
                yield v

    def digest(m):
        original = list(pivots(m))
        spaces = {i: {} for i in [-1, 1]}
        images = {i: {} for i in [-1, 1]}
        for v in original:
            pv = linear(pull, v)
            assert equal(linear(pull, pv), v)
            assert equal(linear(exchange, v), combine([(-1, v)]))
            if m < n:
                dv = linear(differential, v)
                assert equal(linear(differential, pv), linear(pull, dv))
                if m + 1 < n:
                    assert equal(linear(differential, dv), {})
            for parity in [-1, 1]:
                w = combine([(1, v), (parity, pv)])
                if extend(spaces[parity], w) and m < n:
                    extend(images[parity], linear(differential, w))
        assert sum(map(len, spaces.values())) == len(original)
        return dict(
            dimension=len(original),
            parity_dims=[len(x) for x in spaces.values()],
            parity_ranks=[len(x) for x in images.values()],
        )

    def test_disk(c):
        # V=exp(v1) d/dv1, A=exp(v2), scalar labels constant at y=(1,0,0).
        return sum(
            w
            for (axes, powers), w in linear(polynomial, c).items()
            if axes == (1,) and set(powers) <= {1, 3 * n + 2}
        )

    C = {(e, i, n): 1 for i in range(n)}
    Z = linear(differential, C)
    assert equal(linear(pull, Z), combine([(-1, Z)]))
    assert equal(linear(differential, Z), {})
    assert test_disk(Z) == 1
    if n == 2:
        box = {(0, 1, 2, 1, 0): -1}
        Q = {(1, 0, 2, 3): 1, (1, 3, 2, 3): -1}
        assert equal(
            linear(pull, box), combine([(1, box), (1, linear(differential, Q))])
        )
        assert equal(linear(pull, Q), combine([(-1, Q)]))
        assert not equal(linear(differential, Q), {})
        assert test_disk(Q) == 0
    results = [digest(m) for m in range(3)]
    for m, r in enumerate(results):
        if m == n:
            continue
        for p, rank in enumerate(r["parity_ranks"]):
            assert (
                rank + (results[m - 1]["parity_ranks"][p] if m else 0)
                == r["parity_dims"][p]
            )
    return results


if __name__ == "__main__":
    print(json.dumps({n: check_space(n) for n in (2, 3, 4, 5)}, indent=2))

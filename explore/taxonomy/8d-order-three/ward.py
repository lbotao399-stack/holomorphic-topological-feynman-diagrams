"""Straighten the exact connected, derivative-free Ward polynomial in its nine momenta."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, lcm

import numpy as np

from compositions import composed
from cycle import histories, kappa, trees
from kernels import sign

BRACKETS = list(combinations(range(9), 4))
INDEX = {b: i for i, b in enumerate(BRACKETS)}
BASE = len(BRACKETS)
SIGNED = np.zeros((9,) * 4, dtype=np.int64)
for b, i in INDEX.items():
    for p in permutations(b):
        SIGNED[p] = sign(p) * (i + 1)


def necklaces():
    # Cyclic rotations identify the same trace after relabelling the external slots.
    reps = set()
    for inputs in combinations(range(13), 4):
        word = "".join("d" if j in inputs else "s" for j in range(13))
        reps.add(min(word[i:] + word[:i] for i in range(13)))
    return sorted(reps)


def compiled_groups(pattern):
    groups = []
    for a in range(4):
        for inner, outer in product(trees(3-a), trees(a)):
            _, terms = histories(inner, outer, pattern, 0)
            by_cut = defaultdict(dict)
            for (v, j, mapping), multiplicity in terms.items():
                by_cut[v, j][mapping] = multiplicity
            scale = kappa(inner) * kappa(outer)
            if not inner.order or not outer.order:
                scale /= 2
            for (v, j), maps in by_cut.items():
                den, c, basis, factors = composed(inner, outer, v, j)
                groups.append((scale / den, c, basis, factors, maps))
    return groups


def bracket_polynomial(pattern):
    groups = compiled_groups(pattern)
    den = lcm(*(s.denominator for s, c, b, f, m in groups))
    bound = sum(abs(int(s * den)) * sum(abs(i) for i in c) * sum(abs(i) for i in m.values())
                for s, c, b, f, m in groups)
    assert bound < 2**63, "increase the coefficient type before accumulation"
    total = np.zeros(BASE**3, dtype=np.int64)
    for s, c, basis, factors, maps in groups:
        coef = np.array(c, dtype=np.int64) * int(s * den)
        items = list(maps.items())
        for start in range(0, len(items), 32):
            batch = items[start:start + 32]
            v = np.array([m for m, _ in batch], dtype=np.intp)[:, basis]
            ids = SIGNED[tuple(v.transpose(2, 0, 1))]
            p, q, r = (ids[:, f] for f in factors)
            coefficients = np.sign(p) * np.sign(q) * np.sign(r) * coef
            coefficients *= np.array([h for _, h in batch], dtype=np.int64)[:, None]
            p, q, r = abs(p)-1, abs(q)-1, abs(r)-1
            low, high = np.minimum(np.minimum(p, q), r), np.maximum(np.maximum(p, q), r)
            key = (low * BASE + p + q + r - low - high) * BASE + high
            np.add.at(total, key, coefficients)
    return {int(k): int(total[k]) for k in np.flatnonzero(total)}, den, bound


@cache
def straighten_pair(left, right):
    a, b = BRACKETS[left], BRACKETS[right]
    bad = next((i for i in range(4) if a[i] > b[i]), None)
    if bad is None:
        return None
    # Alternation in five vectors in four dimensions, with the other three slots fixed.
    moving = a[bad:] + b[:bad + 1]
    width = 4 - bad
    terms = Counter()
    for picked in combinations(range(5), width):
        if picked == tuple(range(width)):
            continue
        rest = tuple(i for i in range(5) if i not in picked)
        first = a[:bad] + tuple(moving[i] for i in picked)
        second = tuple(moving[i] for i in rest) + b[bad + 1:]
        if len(set(first)) < 4 or len(set(second)) < 4:
            continue
        s = -sign(picked + rest) * sign(first) * sign(second)
        pair = tuple(sorted((INDEX[tuple(sorted(first))], INDEX[tuple(sorted(second))])))
        assert pair < (left, right)
        terms[pair] += s
    return tuple((p, q, v) for (p, q), v in terms.items() if v)


def straighten(raw):
    coeff = dict(raw)
    steps = 0
    for i in reversed(range(BASE)):
        for j in reversed(range(i, BASE)):
            prefix = (i * BASE + j) * BASE
            for k in reversed(range(j, BASE)):
                key = prefix + k
                c = coeff.get(key)
                if not c:
                    continue
                extra, replace = k, straighten_pair(i, j)
                if replace is None:
                    extra, replace = i, straighten_pair(j, k)
                if replace is None:
                    continue
                steps += 1
                del coeff[key]
                for x, y, s in replace:
                    p, q, r = sorted((x, y, extra))
                    target = (p * BASE + q) * BASE + r
                    assert target < key
                    coeff[target] = coeff.get(target, 0) + c * s
    return {k:v for k,v in coeff.items() if v}, steps


def check(pattern):
    raw, den, bound = bracket_polynomial(pattern)
    reduced, steps = straighten(raw)
    if reduced:
        raise AssertionError((pattern, "nonzero polynomial", list(reduced.items())[:5]))
    return dict(raw_terms=len(raw), straightening_steps=steps, denominator=den,
                absolute_bound=bound, residual_terms=len(reduced))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("pattern", nargs="?")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.pattern:
        print(check(args.pattern))
    else:
        from rank import replay
        words = necklaces()
        assert len(words) == comb(13, 4)//13 == 55
        rows = {}
        for pattern in words:
            rows[pattern] = check(pattern)
            histories.cache_clear()
            print(pattern, rows[pattern]["raw_terms"], rows[pattern]["straightening_steps"], flush=True)
        replay("ward.json", rows, args.write)

"""Enumerate local contact channels and check the missing partner pairs."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys
import json

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
import ternary_product as b


def allocations(total, slots):
    if slots == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for other in allocations(total - first, slots - 1):
                yield (first,) + other


def multiplicity(jets):
    # Character weights of the tensor product of symmetric powers.
    hist = {0: 1}
    for j in jets:
        out = Counter()
        for w, c in hist.items():
            for r in range(-j, j + 1, 2):
                out[w + r] += c
        hist = out
    return hist


def symbols():
    trials = [0, 0]
    for k in range(1, 5):
        for m in range(10):
            dimensions = 0
            for degrees in allocations(m, k):
                base = multiplicity(degrees)
                labels = Counter(map(sum, product(*(range(t + 1) for t in degrees))))
                dimensions += sum(labels.values())
                for loop in range(1, 7):
                    total = m + 2 * loop

                    def pairing(weight, order):
                        return sum(
                            base.get(weight - u, 0) for u in range(-order, order + 1, 2)
                        )

                    assert pairing(0, total) == pairing(2, total)
                    trials[0] += 1
                    for order in range(total + 1):
                        # Independent output tensor decomposition via spins
                        # total, total-2, ..., abs(total-2*order).
                        upper = base.get(abs(total - 2 * order), 0) - base.get(
                            total + 2, 0
                        )
                        assert labels[order - loop] == upper
                        trials[1] += 1
            assert dimensions == comb(m + 2 * k - 1, m)
    return trials


def delta(i, j):
    return int(i == j)


def pair_term(k, c, f, d, e):
    if k in (0, 2):
        return F(delta(c, f) * delta(d, e), 2)
    return -F(delta(c, e) * delta(f, d) + delta(c, d) * delta(f, e), 4)


def raw(i):
    # Pauli traces with the fundamental normalization.
    poly = {}
    for a, h, c, f in product(range(3), repeat=4):
        trace = F(
            delta(a, h) * delta(c, f)
            - delta(a, c) * delta(h, f)
            + delta(a, f) * delta(h, c),
            8,
        )
        if trace:
            poly[
                tuple(
                    [b.letter("beta", j, v) for j, v in enumerate((a, h, c))]
                    + [b.letter("gamma", i, f)]
                )
            ] = trace
    variation = b.first_fan(poly)
    changed = {
        w: -v / 2
        for w, v in variation.items()
        if any(x[0] == "gamma" and x[3] for x in w)
    }
    two_ghost = {w: v for w, v in variation.items() if w not in changed}
    assert all(sum(x[0] == "ghost" for x in w) == 2 for w in two_ghost)
    expected = defaultdict(F)
    for k, c, f, d, e in product(range(3), repeat=5):
        value = pair_term(k, c, f, d, e)
        if value:
            for a, h, spin in b.SPIN:
                b.add(
                    expected,
                    (
                        b.letter("ghost", 0, d, [a]),
                        b.letter("gamma", k, e, [h]),
                        b.letter("beta", k, c),
                        b.letter("gamma", i, f),
                    ),
                    value * spin,
                )
    assert changed == dict(expected)
    return [len(two_ghost), len(changed)]


def channels():
    # Keep the ordered position labels before any color evaluation.
    def gamma(i, order=0):
        return (1 << i, order)

    def beta(i):
        return (7 ^ (1 << i), 0)

    ghost = (0, 1)
    counts = Counter()
    for i in range(3):
        start = list(map(beta, range(3))) + [gamma(i)]
        tests = [
            ("word", start),
            ("one_pair", [beta(j) for j in range(3) if i != j] + [ghost, ghost]),
        ]
        for j in range(3):
            tests.append(
                (
                    "classical",
                    start[:j]
                    + [gamma((j + 1) % 3), gamma((j + 2) % 3)]
                    + start[j + 1 :],
                )
            )
            tests.append(("two_partners", [beta(j), gamma(i), ghost, gamma(j, 1)]))
        for category, word in tests:
            for loop in [1, 2]:
                for slots in combinations(word, loop + 1):
                    remainder = [
                        sum((t >> j) & 1 for t, _ in slots) - loop for j in range(3)
                    ]
                    if set(remainder) <= {0, 1}:
                        counts[category, sum(v for _, v in slots)] += 1
    assert sum(counts.values()) == 63 and counts["two_partners", 1] == 9
    return {f"{k}_order_{j}": v for (k, j), v in sorted(counts.items())}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "two_ghost_and_differentiated_scalar_terms": [raw(i) for i in range(3)],
                "allowed_slots": channels(),
                "one_and_two_output_tests": symbols(),
            },
            indent=2,
        )
    )

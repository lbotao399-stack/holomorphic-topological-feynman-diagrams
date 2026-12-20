"""Project the two Ward terms onto the three pairs and the directed five-cycle."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, lcm

import numpy as np
from flint import fmpz_mat

from annulus import HERE, ward

ins = ward.ins
sign = ins.tw.perm_sign


def ribbon(legs):
    """Nine trivalent vertices and one symmetrized four-valent trace."""
    index = {}
    partner = list(range(31))
    for j, e in enumerate(k for row in legs for k in row):
        if e in index:
            i = index[e]
            partner[j], partner[i] = i, j
        else:
            index[e] = j
    slots = [index[i] for i in range(11, 20)]
    lookup = {x: i for i, x in enumerate(slots)}
    patterns = Counter()
    step = [0] * 31
    for bits in range(512):
        for i in range(9):
            j = 3 * i
            step[j : j + 3] = (
                (j + 2, j, j + 1) if (bits >> i) & 1 else (j + 1, j + 2, j)
            )
        for order in permutations((28, 29, 30)):
            first = (27, *order)
            for i, j in zip(first, first[1:] + first[:1], strict=True):
                step[i] = j
            words = []
            used = set()
            for pos in slots:
                if pos in used:
                    continue
                word = []
                cur = pos
                while True:
                    if cur in lookup:
                        word.append(lookup[cur])
                        used.add(cur)
                    cur = step[partner[cur]]
                    if cur == pos:
                        break
                words.append(tuple(word))
            if sorted(map(len, words)) == [2, 2, 5]:
                patterns[tuple(sorted(words, key=len))] += (-1) ** bits.bit_count()
    return {p: c for p, c in patterns.items() if c}


def allocations(weights):
    """Keep projector 3 in the spectator pair at the last two positions."""
    total = Counter()
    for (a, b, cycle), c in weights.items():
        for swap, left, right, off in product(
            (False, True), (False, True), (False, True), range(5)
        ):
            out = [None] * 9 + [2, 5]
            for j, (pair, flip) in enumerate(
                zip((b, a) if swap else (a, b), (left, right), strict=True)
            ):
                out[pair[flip]], out[pair[not flip]] = j, j + 3
            for t, v in enumerate(cycle):
                out[v] = 6 + (off + t) % 5
            total[tuple(out)] += sign(out) * c
    return {k: c for k, c in total.items() if c}


def scalar(p):
    table = np.zeros((11,) * 5, dtype=np.int64)
    for m in combinations(range(11), 5):
        a = int(fmpz_mat([p[i] for i in m]).det())
        for t in permutations(range(5)):
            table[tuple(m[i] for i in t)] = a * sign(t)

    def evaluate(poly, weights):
        if not weights:
            return F(0)
        den = lcm(*(c.denominator for c in poly.values()))
        code = np.array(list(weights))
        vector = np.array(list(weights.values()))
        inds = {m: table[tuple(code[:, m].T)] for term in poly for m in term}
        assert sum(map(abs, weights.values())) * int(abs(table).max()) ** 3 < 2**61
        answer = 0
        for (i, j, k), c in poly.items():
            answer += int(c * den) * int(vector @ (inds[i] * inds[j] * inds[k]))
        return F(answer, den)

    return evaluate


def main():
    data = json.loads((HERE.parent / "ce/detector.json").read_text())
    detector = data["sl8_cycle"]
    evaluate = scalar(detector["momenta"])
    total = F(0)
    for th, root, _, aut in ins.rooted():
        outputs, spokes, legs, _ = ins.operators(th, root)
        assert len(outputs) == 5 + len(spokes)
        traces = ribbon(legs[:-1] + [legs[-1][:-2]])
        words = allocations(traces)
        v = evaluate(ins.terms(th, root), words) * F(
            3, 6 * aut * factorial(4 - len(spokes))
        )
        total += v
        print(*th.pqr, root, len(traces), len(words), v, flush=True)
    print("Q0 O3", detector["value"])
    print("Q2 O1", total)
    print("Q1 O2 by Stokes", -F(detector["value"]) - total)


if __name__ == "__main__":
    main()

"""Relative planar calculation for the absolute puncture and odd bulk terms."""

import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "further-twist" / "coherence")
)
from planar import Echelon, P, boundary, lower, words


def upper_bounds(t, minimum):
    terms = defaultdict(lambda: [[], []])
    for charge, word in words(2 * t, minimum):
        terms[len(word)][charge // 2].append(word)
    dimension = {}
    rank = {}
    previous = None
    previous_ids = {}
    previous_differential = {}
    for n in range(minimum, max(terms, default=minimum) + 1):
        zero, two = terms[n]
        ids = {w: i for i, w in enumerate(zero)}
        quotient = Echelon()
        for w in two:
            assert quotient.add({ids[b]: c for b, c in lower(w)})
        basis = [i for i in range(len(zero)) if i not in quotient.rows]
        dimension[n] = len(basis)
        assert dimension[n] == len(zero) - len(two)
        image = Echelon()
        differential = {}
        for i in basis:
            x = {}
            if previous is not None:
                fused = Counter()
                for w, c in boundary(zero[i]):
                    fused[previous_ids[w]] += c
                x = previous.reduce(fused)
                square = Counter()
                for j, c in x.items():
                    for k, value in previous_differential[j].items():
                        square[k] += c * value
                assert all(v % P == 0 for v in square.values())
            differential[i] = x
            image.add(x)
        rank[n] = len(image.rows)
        previous = quotient
        previous_ids = ids
        previous_differential = differential
    excess = {}
    for n in range(minimum + 1, max(dimension) + 1):
        free = dimension[n] - rank[n] - rank.get(n + 1, 0)
        assert free >= 0
        if free:
            excess[n] = free
    print(
        "T",
        t,
        "from n",
        minimum,
        "dimensions",
        *dimension.values(),
        "ranks from next n",
        *list(rank.values())[1:],
        "left",
        excess,
    )
    return dimension, excess


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    print("prime", P)
    for t in range(1, 13):
        # If n-T >= 3 then 2(n-T) is at most 10 minus the cost
        # of Hamiltonians of polynomial degree five or higher.
        # Thus n <= 2 + 4 + 5 + 4 = 15 and T <= 12.
        minimum = {4: 1, 6: 5, 8: 9}.get(t, t + 2)
        dims, residual = upper_bounds(t, minimum)
        if t == 4:
            assert not dims[1] and residual == {7: 1}
            assert sum((-1) ** n * d for n, d in dims.items()) == -1
        else:
            assert not residual
    shifts = (0, 7, 9, 16)
    assert [7 + a - 4 for a in shifts] == [3, 10, 12, 19]
    print("puncture T=4 degrees", *(7 + a - 4 for a in shifts))
    for t in (6, 8):
        minimum = {6: 5, 8: 9}[t]
        planar_degrees = [d + t - a for d in (t + 10, t + 11) for a in shifts]
        assert min(planar_degrees) > minimum
        print(
            "T", t, "tested degrees", t + 10, t + 11, "planar degrees", *planar_degrees
        )
    print("positive weight maximum 19, attained only for T=4")
    assert 10 + 10 > 19


if __name__ == "__main__":
    main()

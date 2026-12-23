"""Compare every normalized generator formula with odd/regular.py through order six."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(
    0,
    sys.argv[1]
    if len(sys.argv) > 1
    else str(Path(__file__).resolve().parents[2] / "odd"),
)
import regular as reference

reference.P = 251
X, Y = ("A", 0, 0), ("D", 0, 0)
limit = 6


def code(letter):
    t, p, q = letter
    return (1 + "ADY".index(t)) * 4096 + 64 * p + q


def expected():
    totals = Counter()
    for kind in "ADY":
        for p in range(limit + 1):
            for q in range(int(kind == "Y"), limit + 1 - p):
                letter = (kind, p, q)
                if letter in (X, Y, reference.K, reference.F):
                    continue
                linear = [((a, b), c) for a, b, c in reference.derivative(letter)]
                for inputs, value in linear + list(
                    reference.corrections(letter).items()
                ):
                    ex = tuple(x for x in inputs if x[0] != "Y")
                    if len(set(ex)) != len(ex):
                        continue
                    term = list(inputs)
                    mode = 0
                    for k, special in enumerate((X, Y), 1):
                        if special in term:
                            value = -value * (-1) ** term.index(special)
                            term.remove(special)
                            mode = k
                            break
                    value *= (-1) ** sum(
                        i > j and i[0] != "Y" and j[0] != "Y"
                        for i, j in combinations(term, 2)
                    )
                    totals[code(letter), mode, tuple(sorted(map(code, term)))] += value
    return {k: v % reference.P for k, v in totals.items() if v % reference.P}


def main():
    expect = expected()
    actual = {}
    counts = Counter()
    for line in sys.stdin:
        g, k, c, *seq = map(int, line.split())
        key = (g, k, tuple(seq))
        assert key not in actual
        actual[key] = c
        counts[k] += 1
    assert actual == expect, (
        len(actual),
        len(expect),
        sorted((k, c, expect.get(k)) for k, c in actual.items() if expect.get(k) != c)[
            :6
        ],
    )
    print(
        "order",
        limit,
        "matching coefficients",
        len(actual),
        "jet and two translation parts",
        *(counts[i] for i in range(3)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    main()

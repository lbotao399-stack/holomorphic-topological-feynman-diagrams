"""Projected source signs, old-slot filtration and outgoing degrees."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

assert __debug__


def add(*summands):
    total = Counter()
    for scale, terms in summands:
        for word, v in terms.items():
            if "BG" not in word:
                total[word] += scale * v
    return {w: v for w, v in total.items() if v}


def compose(operator, terms):
    return add((1, {operator + w: v for w, v in terms.items()}))


def coupled():
    # S is the original spinor source less the contact correction.
    # c is the differential of the fifth change L, e the spinor error.
    # D is positive on the right side of the constrained equation.
    sources = {"S": 1, "GL": -1, "GF": 1, "JD": 1}
    pure = {"P": 1, "ZD": -1}
    rules = {
        "B": {},
        "G": {},
        "J": {"G": 1},
        "Z": {"BJ": 1},
        "D": {},
        "P": {"BS": -1},
        "S": {"GA": -1},
        "A": {},
        "L": {"c": 1},
        "c": {},
        "F": {"A": -1, "c": 1, "D": 1},
        "e": {"GD": -1},
        "U": {"e": 1, "JD": 1},
        "K": add((-1, sources)),
        "k": add((-1, sources), (1, {"e": 1, "JD": 1})),
    }

    def differential(terms):
        out = []
        for word, coefficient in terms.items():
            for i, letter in enumerate(word):
                for value, factor in rules[letter].items():
                    new = word[:i] + value + word[i + 1 :]
                    out.append((coefficient * factor, {new: 1}))
                if letter in "BG":
                    coefficient *= -1
        return add(*out)

    assert all(not differential(d) for d in rules.values())
    assert not differential(sources)
    assert not add((1, differential(pure)), (1, compose("B", sources)))
    contact = add((1, pure), (1, {"BK": 1}))
    corrected = add((1, pure), (1, {"Bk": 1, "BU": -1}))
    assert not differential(contact) and not differential(corrected)
    assert not differential({"k": 1, "U": -1, "K": -1})
    assert differential(add((1, sources), (-1, {"JD": 1}))) == {"GD": -1}
    assert differential(add((1, corrected), (1, {"ZD": 1}))) == {"BJD": 1}
    assert differential(add((1, corrected), (1, {"BU": 1}))) == {"Be": -1, "BJD": -1}
    print("corrected source", sorted(sources.items()))
    print("corrected projection", sorted(corrected.items()))


def fields():
    previous = run_path(str(Path(__file__).with_name("flag-sources.py")))
    labels = [(9, h - r, r) for _, h, _, r, _ in previous["labels"]() if r < 3]
    # Tenth unprescribed pure rows start at seven with one or no old
    # vector. The prescribed one-form at six uses the same upper bound.
    for first, flags in ((6, 1), (5, 1), (4, 0)):
        for r in range(flags + 1):
            labels.extend((10, h - r, r) for h in range(first, 8 + r))
    labels += [(10, 7, 1), (10, 7, 0)]  # high error and paired error
    labels += [(11, 5, 0), (11, 4, 0), (11, 3, 0)]
    low = sorted((n, i, r) for n, i, r in labels if i < 5)
    assert low == [(10, 4, 0), (10, 4, 1), (11, 3, 0), (11, 4, 0)]
    print("low determinant, assignment, flags", low)
    # Test remaining weights, before allowing any upper operator index.
    for n, i in product(range(9, 12), range(5, 8)):
        at = [r for k, j, r in labels if (k, j) == (n, i)]
        if at:
            weight = 10 * (12 - n - max(at))
            assert weight >= 10
            print(
                "high determinant, assignment, flags, minimum weight",
                n,
                i,
                max(at),
                weight,
            )
    # Cutting a flag in the differentiated contact, or supplying a new
    # one at its site, must use the total number of assignments.
    transitions = set()
    for n, i, r in labels:
        for s, u, a, b in product((10, 11), range(r + 1), range(5), range(9)):
            if n >= s or u > s - n:
                continue
            out = (s, i + b - 1, r - u + a)
            if out[1] < 5 or out not in labels:
                continue
            if i < 5:
                # Contact from J to K: the only independent high
                # coefficient at eleven is the scalar lifted from a4.
                # Its exact rule is -A gamma7 + i_R a6, both i=6.
                assert out == (11, 5, 0) and n == 10
            transitions.add((n, s, i, out[1]))
    print(
        "contact assignment ranges before the scalar restriction", sorted(transitions)
    )
    # The saturated first variation is prescribed, never a free field.
    assert (11, 5, 1) not in labels
    assert 5 + 2 == 6 + 1 and 5 - 1 == 4  # B_2 on the first flag of J2(5)


def outgoing():
    for t in range(5, 9):
        q = 27 - 2 - t
        assert 17 <= q <= 20
        if t <= 7:
            assert 17 <= q - 1 <= 19
        print("total vectors, q for source, q for primitive", t, q, q - 1)
    for j in (11, 12):
        for i in range(5, 8):
            degree = 29 - 2 * j - i
            if degree >= 0:
                assert degree <= 2 and i + degree + 1 <= 8
                print(
                    "projection, assignment, positive vectors, outgoing",
                    j,
                    i,
                    degree,
                    degree + 1,
                )


if __name__ == "__main__":
    coupled()
    fields()
    outgoing()

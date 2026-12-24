"""Check all three power-seven flows and the full induced self-bracket at fourteen."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def add(*expressions):
    out = defaultdict(Fraction)
    for coefficient, expression in expressions:
        for key, value in expression.items():
            out[key] += coefficient * value
    return {k: v for k, v in out.items() if v}


def bracket(left, right):
    # Two interaction inputs have symmetric odd bracket. The generator
    # in an interaction-generator pair always occurs on the right.
    out = defaultdict(Fraction)
    for ((i, a), x), ((j, b), y) in product(left.items(), right.items()):
        if i + j == 0:
            continue  # no closed field to contract
        if i == j == 10:
            continue  # no vector to contract
        out[i + j - 1, *sorted((a, b))] += x * y
    return dict(out)


def differential(letter):
    # Q on the three successive generators. D, E, F are d2 of Z2, Z4, Z6.
    return {
        "Z0": {(0, "A0"): 1, (2, "d2Z0"): 1},
        "Z2": {(2, "A2"): 1, (2, "d2Z0"): -1, (4, "D"): 1},
        "Z4": {(4, "A4"): 1, (4, "D"): -1, (6, "E"): 1},
        "Z6": {(6, "A6"): 1, (6, "E"): -1, (8, "F"): 1},
        "Z8": {(8, "A8"): 1, (8, "F"): -1, (10, "A10"): 1},
    }[letter]


def flow(a, z):
    qz = add(*[(value, differential(name)) for (_, name), value in z.items()])
    # Integrate the actual two terms of the velocity, in units 6/(2^32 pi^20).
    velocity = [bracket(a, z), bracket(qz, z)]
    change = add(*[((-1) ** j * Fraction(1, j + 1), v) for j, v in enumerate(velocity)])
    end = add((1, a), (-1, qz))
    # The interaction part of each velocity is Q-closed.
    dchange = add((-1, bracket(a, qz)), (Fraction(1, 2), bracket(qz, qz)))
    assert add((1, bracket(a, a)), (2, dchange)) == bracket(end, end)
    return end, change, dchange


def check():
    a = {(i, f"A{i}"): 1 for i in range(0, 11, 2)}
    b, first, df = flow(a, {(0, "Z0"): 1, (2, "Z2"): 1})
    c, second, ds = flow(b, {(4, "Z4"): 1})
    assert c == {(6, "A6"): 1, (6, "E"): -1, (8, "A8"): 1, (10, "A10"): 1}
    change = add((1, first), (1, second))
    assert min(w for w, *_ in second) == 7
    assert min(w for w, *_ in bracket(b, b)) == 7
    direct = add((1, bracket(a, a)), (2, df), (2, ds))
    assert direct == bracket(c, c)
    assert min(w for w, *_ in direct) == 11
    for w in [1, 3, 5, 7, 9, 11]:
        terms = [(x, y, str(v)) for (i, x, y), v in sorted(change.items()) if i == w]
        print("change", w, terms)
        square = [(x, y, str(v)) for (i, x, y), v in sorted(direct.items()) if i == w]
        print("square", w, square)
    assert {k: v for k, v in change.items() if k[0] == 7} == {
        (7, "A6", "Z2"): 1,
        (7, "A8", "Z0"): 1,
        (7, "A4", "Z4"): Fraction(1, 2),
        (7, "D", "Z4"): -Fraction(1, 2),
    }
    assert {k: v for k, v in change.items() if k[0] == 9} == {
        (9, "A8", "Z2"): 1,
        (9, "A10", "Z0"): 1,
        (9, "A6", "Z4"): 1,
        (9, "E", "Z4"): -Fraction(1, 2),
    }

    z = {(6, "Z6"): 1, (8, "Z8"): 1}
    end, third, dt = flow(c, z)
    assert end == {}
    assert third == add((Fraction(1, 2), bracket(c, z)))
    assert {k[0] for k in third} == {11, 13, 15, 17}
    assert add((1, direct), (2, dt)) == {}
    assert add((1, bracket(a, a)), (2, df), (2, ds), (2, dt)) == {}
    assert {k: v for k, v in third.items() if k[0] == 11} == {
        (11, "A6", "Z6"): Fraction(1, 2),
        (11, "E", "Z6"): Fraction(-1, 2),
    }
    for w in range(11, 18, 2):
        terms = [(x, y, str(v)) for (i, x, y), v in sorted(third.items()) if i == w]
        print("third change", w, terms)
    print("Power seven removed, no self-bracket at fourteen")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()

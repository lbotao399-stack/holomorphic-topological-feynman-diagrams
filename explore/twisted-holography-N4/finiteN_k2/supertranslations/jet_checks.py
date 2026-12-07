"""Specialize positive jets to a diagonal rescaling of the three odd coordinates."""

from fractions import Fraction
from itertools import combinations
from math import factorial, prod

from boundary_checks import BMN, trace_derivative
from boundary import ALG, INDEX, add, threshold_words
from holography.bg_complex_k import BGk
from holography.bg_supertranslations import Supertranslations
from holography.bg_words import n4_letters


def jet_checks():
    alg, keys = n4_letters(18)
    move = Supertranslations(BGk(alg, 1), keys)
    base = {}
    for coefficient, words in threshold_words():
        add(base, {words: coefficient})

    differential_count = 0
    translation_count = 0
    tower_count = 0
    for rates in (((1, 1, 1), (1, 1, 1)), ((1, 2, 4), (2, 3, 5))):
        projected = []
        weights = []
        for m, n, subset in keys:
            w1, w2 = (sum(row[i - 1] for i in subset) for row in rates)
            weights.append((w1, w2))
            coefficient = Fraction(w1**m * w2**n, factorial(m) * factorial(n))
            projected.append((INDEX.get(subset), coefficient if subset else 0))

        for letter, (m, n, subset) in enumerate(keys):
            target, coefficient = projected[letter]
            actual = {}
            for c, (i, j) in alg.Q[letter]:
                first, x = projected[i]
                second, y = projected[j]
                if x and y:
                    add(actual, {(first, second): c * x * y})
            expected = {}
            if coefficient:
                add(expected, ALG.Qword((target,)), coefficient)
            assert actual == expected, (rates, keys[letter])
            differential_count += 1
            if 3 * (m + n) + 2 * len(subset) <= 15:
                for axis, direction in enumerate(("z1", "z2")):
                    ((word, multiplicity),) = move.word((letter,), direction)
                    image, shifted = projected[word[0]]
                    assert (
                        image == target
                        and multiplicity * shifted
                        == weights[letter][axis] * coefficient
                    )
                    assert multiplicity == 1 + (m, n)[axis]
                    translation_count += 1

        for degree in range(4):
            for directions in combinations((1, 2, 3), degree):
                initial = base
                for direction in directions:
                    initial = trace_derivative(initial, direction, BMN)
                charge = [4 + int(i in directions) for i in (1, 2, 3)]
                w1, w2 = (sum(q * x for q, x in zip(charge, row)) for row in rates)
                # Expand total derivatives before applying each letter substitution.
                for directions_z in (
                    ("z1",),
                    ("z2",),
                    ("z1", "z1"),
                    ("z2", "z2"),
                    ("z1", "z2"),
                ):
                    poly = initial
                    for z in directions_z:
                        poly = trace_derivative(poly, z, move)
                    actual = {}
                    for words, c in poly.items():
                        image = tuple(
                            tuple(projected[letter][0] for letter in word)
                            for word in words
                        )
                        factor = prod(
                            projected[letter][1] for word in words for letter in word
                        )
                        add(actual, {image: c * factor})
                    eigenvalue = w1 ** directions_z.count(
                        "z1"
                    ) * w2 ** directions_z.count("z2")
                    assert actual == {w: eigenvalue * c for w, c in initial.items()}
                    tower_count += 1
    return dict(
        letter_cutoff=18,
        differential_on_letters=differential_count,
        taylor_derivatives=translation_count,
        specialized_trace_polynomials=tower_count,
    )

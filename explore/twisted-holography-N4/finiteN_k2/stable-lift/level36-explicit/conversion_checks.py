"""Original meson controls for centring, empty words and the endpoint action.

The formal empty meson is independent.  All native controls are polynomial:
each inverse entry is replaced by a signed cofactor, with det(m)^2 included.
No relative quotient is used to remove an output of the native differential.
"""

from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path

import original_words as words
import endpoint_check
from primary import ALG
from holography.bg_complex_k import BGk, T
from polarized import add, delta, extend, minor_primitive

HERE = Path(__file__).resolve().parent


class IdentityAlgebra:
    """Only add the literal identity; preserve every nonempty original word."""
    def __init__(self):
        self.par = dict(enumerate(ALG.par))
        self.par[-1] = 0

    def pword(self, word):
        return ALG.pword(tuple(letter for letter in word if letter != -1))

    def canon_cyclic(self, word):
        return ALG.canon_cyclic(tuple(letter for letter in word if letter != -1))

    def __getattr__(self, key):
        return getattr(ALG, key)


def native_diagrams(poly):
    original = endpoint_check.ALG
    identity_algebra = IdentityAlgebra()
    endpoint_check.ALG = identity_algebra
    bg = BGk(ALG, 3)
    identity_bg = BGk(identity_algebra, 3)
    out = {}
    try:
        for (letters, permutation, marks), coefficient in poly.items():
            expanded = endpoint_check.in_mesons(
                {(permutation, marks): coefficient}, identity_bg, 2, letters)
            for monomial, value in expanded.items():
                factors = []
                for kind, word, a, b in monomial:
                    word = tuple(letter for letter in word if letter != -1)
                    if kind == T and not word:
                        value *= 2
                    else:
                        factors.append((kind, word, a, b))
                sign, key = bg.canon(factors)
                if sign:
                    add(out, key, value * sign)
    finally:
        endpoint_check.ALG = original
    return out


def raw_words_diagram(factors):
    """Keep empty paths before their independent polynomial comparison."""
    letters, marks, permutation, displayed_odd = [], [], [], []
    for word in factors:
        start = len(letters)
        for token in word:
            if token in (100, 101):
                if len(letters) == start or marks[-1] != "x":
                    letters.append(-1)
                    marks.append("x")
                marks[-1] = "y" if token == 100 else "h"
                if token == 101:
                    displayed_odd.append(("h", len(letters) - 1))
            else:
                letters.append(token)
                marks.append("x")
                if words.parity(token):
                    displayed_odd.append(("f", len(letters) - 1))
        assert len(letters) > start
        permutation.extend((*range(start + 1, len(letters)), start))
    original_odd = [("h", i) for i, mark in enumerate(marks) if mark == "h"]
    original_odd += [("f", i) for i, letter in enumerate(letters) if words.parity(letter)]
    order = [original_odd.index(token) for token in displayed_odd]
    sign = (-1)**sum(a > b for i, a in enumerate(order) for b in order[i+1:])
    return sign, (tuple(letters), tuple(permutation), "".join(marks))


def native_words(poly):
    diagrams = {}
    for factors, coefficient in poly.items():
        sign, diagram = raw_words_diagram(factors)
        add(diagrams, diagram, coefficient * sign)
    return native_diagrams(diagrams)


def native_endpoint(poly):
    bg, out = BGk(ALG, 3), {}
    for monomial, coefficient in poly.items():
        extend(out, bg.Delta(list(monomial), 2), coefficient)
    return out


def native_classical(poly):
    bg, out = BGk(ALG, 3), {}
    for monomial, coefficient in poly.items():
        extend(out, bg.Q(list(monomial)), coefficient)
    return out


def compute():
    empty_path_rows = []
    for factors in (((100,),), ((100, 100),), ((101, 100),),
                    ((0, 100, 100),), ((5, 100, 100, 6),),
                    ((0, 101, 100, 5),), ((101, 100, 0, 5),),
                    ((5,), (0, 101, 100))):
        sign, reduced = words.canonical_product(factors)
        before = native_words({factors: Fraction(1)})
        after = native_words({reduced: Fraction(sign)}) if sign else {}
        assert before == after
        assert native_endpoint(before) == native_endpoint(after)
        empty_path_rows.append({"original_words": factors, "reduced_words": reduced,
                                "reduction_coefficient": sign,
                                "complete_native_terms": len(before), "residual": 0})

    endpoint_controls = 0
    classical_controls = 0
    native_centring_controls = 0
    # Every physical parity assignment, every three-row permutation, and
    # every position of a single h with zero or one y is checked.
    for parities in product((0, 1), repeat=3):
        letters = tuple(5 if odd else 0 for odd in parities)
        for permutation in permutations(range(3)):
            for h in range(3):
                for y in (-1, *[i for i in range(3) if i != h]):
                    marks = ["x"] * 3
                    marks[h] = "h"
                    if y >= 0:
                        marks[y] = "y"
                    diagram = letters, permutation, "".join(marks)
                    poly = words.from_diagrams({diagram: Fraction(1)})
                    native = native_diagrams({diagram: Fraction(1)})
                    original_image = native_endpoint(native)
                    symbolic_image = words.endpoint(poly)
                    assert original_image == native_words(symbolic_image)
                    assert native_classical(native) == native_words(words.classical(poly))
                    endpoint_controls += 1
                    centred = words.center_by_type(poly)
                    assert words.endpoint(centred) == words.center_by_type(symbolic_image)
                    assert words.classical(centred) == words.center_by_type(words.classical(poly))
                    classical_controls += 1
                    # Independent native tests include all physical parities,
                    # both connected orientations, and every h/y position.
                    if permutation in ((1, 2, 0), (2, 0, 1)):
                        assert native_endpoint(native_words(centred)) == native_words(
                            words.center_by_type(symbolic_image))
                        native_centring_controls += 1
    # The full rank-two minor reaches the two-inverse boundary while its
    # complete differential has no inverse entries.  It is checked natively.
    boundary_controls = []
    for letters in ((0, 1, 2), (5, 1, 7), (5, 6, 7)):
        positive = {(letters, permutation, marks): coefficient
                    for (permutation, marks), coefficient in minor_primitive(3, 2).items()}
        native = native_diagrams(positive)
        expected = words.endpoint(words.from_diagrams(positive))
        assert native_endpoint(native) == native_words(expected)
        boundary_controls.append({"letters": letters, "complete_native_terms": len(native),
                                  "residual": 0})
    trace_checks = []
    for letter in (0, 1, 2, 5, 6, 7, 14):
        assert not words.center_word((letter,))
        assert not words.classical({((letter,),): Fraction(1)})
        # An open auxiliary word makes this an equality of matrix words,
        # rather than only an equality after taking a bare physical trace.
        for suffix in ((101,), (1, 101), (100, 2, 101)):
            sign, key = words.canonical_product(((letter,) + suffix,))
            poly = {key: Fraction(sign)} if sign else {}
            assert words.classical(words.center_by_type(poly)) == words.center_by_type(words.classical(poly))
            assert native_classical(native_words(poly)) == native_words(words.classical(poly))
        trace_checks.append(letter)
    return {"ambient_algebra": "formal mesons localized at the independent det(m)",
            "physical_rank": 2, "auxiliary_flavours": 3,
            "every_native_comparison_is_polynomial": True,
            "native_endpoint_controls": endpoint_controls,
            "native_classical_controls": endpoint_controls,
            "complete_centring_endpoint_and_classical_controls": classical_controls,
            "independent_native_centring_controls": native_centring_controls,
            "empty_formal_meson_path_controls": empty_path_rows,
            "two_inverse_boundary_controls": boundary_controls,
            "exact_centred_trace_and_trace_differential_zero_letters": trace_checks,
            "native_classical_controls_for_all_seven_physical_letters": 21,
            "all_residuals": 0,
            "complete_level36_lift": False, "new_score_credit": "0"}


if __name__ == "__main__":
    result = compute()
    (HERE / "conversion-checks.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))

"""Exact original-matrix expansion of the published centred-letter seed.

The two auxiliary tokens encode the contractions written psi*m^(-1)*barpsi
and u*barpsi in the existing one-sided construction. Their ambient ring is
the localized FORMAL MESON algebra: m is its independent empty meson. This
does not invert barpsi*psi in the finite physical Grassmann algebra.

Only literal empty-word concatenations are simplified. Every nonempty meson
word is retained. At most two inverse-meson insertions occur; multiplication
by det(m)^2 and adjugate replacement makes every term polynomial separately.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from primary import ALG
from polarized import add, cycles, extend, delta

AUXILIARY_Y = 100
AUXILIARY_H = 101
AUXILIARY_FLAVOURS = 3
IDENTITY_MATRIX = -1


def parity(letter):
    if letter == IDENTITY_MATRIX:
        return 0
    if letter == AUXILIARY_Y:
        return 0
    if letter == AUXILIARY_H:
        return 1
    return ALG.par[letter]


def word_parity(word):
    return sum(map(parity, word)) % 2


@lru_cache(maxsize=131072)
def cyclic(word):
    if not word:
        return 1, ()
    best, chosen = None, None
    for cut in range(len(word)):
        rotated = word[cut:] + word[:cut]
        sign = (-1)**(word_parity(word[:cut]) * word_parity(word[cut:]))
        if best is None or rotated < best:
            best, chosen = rotated, sign
        elif rotated == best and chosen != sign:
            return 0, ()
    return chosen, best


def canonical_product(words):
    coefficient, factors = 1, []
    for word in words:
        # Empty formal-meson paths contract an inverse m with m:
        # Y*Y=Y and H*Y=H.  Here m is the independent empty meson;
        # no matrix is inverted in a finite Grassmann algebra.
        # No physical field or nonempty meson word is changed here.
        word = list(word)
        changed = True
        while changed and len(word) > 1:
            changed = False
            for i in range(len(word)):
                j = (i + 1) % len(word)
                if word[i] in (AUXILIARY_Y, AUXILIARY_H) and word[j] == AUXILIARY_Y:
                    del word[j]
                    changed = True
                    break
        if not word:
            coefficient *= 2
            continue
        if word == [AUXILIARY_Y]:
            # Both endpoint fields are odd, so Tr(psi*m^-1*barpsi)=-k.
            coefficient *= -AUXILIARY_FLAVOURS
            continue
        sign, canonical = cyclic(tuple(word))
        if not sign:
            return 0, ()
        coefficient *= sign
        factors.append(canonical)
    coefficient *= (-1)**sum(
        word_parity(a) * word_parity(b)
        for i, a in enumerate(factors) for b in factors[i+1:] if a > b
    )
    factors.sort()
    if any(a == b and word_parity(a) for a, b in zip(factors, factors[1:])):
        return 0, ()
    return coefficient, tuple(factors)


def diagram_words(diagram):
    letters, perm, marks = diagram
    original_odd = [("h", i) for i, m in enumerate(marks) if m == "h"]
    original_odd += [("f", i) for i, letter in enumerate(letters) if parity(letter)]
    words, displayed_odd = [], []
    for loop in cycles(perm):
        word = []
        for i in loop:
            if letters[i] != IDENTITY_MATRIX:
                word.append(letters[i])
            if parity(letters[i]):
                displayed_odd.append(("f", i))
            if marks[i] == "y":
                word.append(AUXILIARY_Y)
            elif marks[i] == "h":
                word.append(AUXILIARY_H)
                displayed_odd.append(("h", i))
            else:
                assert marks[i] == "x"
        words.append(tuple(word))
    permutation = [original_odd.index(token) for token in displayed_odd]
    sign = (-1)**sum(a > b for i, a in enumerate(permutation) for b in permutation[i+1:])
    normalized, key = canonical_product(words)
    return sign * normalized, key


def words_diagram(words):
    """Insert literal identities between consecutive auxiliary connections."""
    letters, marks, permutation = [], [], []
    for word in words:
        start = len(letters)
        for token in word:
            if token in (AUXILIARY_Y, AUXILIARY_H):
                if len(letters) == start or marks[-1] != "x":
                    letters.append(IDENTITY_MATRIX)
                    marks.append("x")
                marks[-1] = "y" if token == AUXILIARY_Y else "h"
            else:
                letters.append(token)
                marks.append("x")
        assert len(letters) > start
        permutation.extend((*range(start + 1, len(letters)), start))
    diagram = tuple(letters), tuple(permutation), "".join(marks)
    sign, original = diagram_words(diagram)
    assert sign in (-1, 1) and original == words
    return sign, diagram


def endpoint(poly, max_terms=None, progress=False):
    """Full original endpoint action with the determinant vacuum retained.

    The original endpoint rule applies before any empty-word reduction.
    Literal identity slots have zero physical parity and trace equal to two.
    """
    out = {}
    for index, (words, coefficient) in enumerate(poly.items()):
        sign, (letters, permutation, marks) = words_diagram(words)
        for (other, tags), value in delta({(permutation, marks): sign * coefficient},
                                          AUXILIARY_FLAVOURS, 2).items():
            factor, key = diagram_words((letters, other, tags))
            if factor:
                add(out, key, value * factor)
        if max_terms is not None and len(out) > max_terms:
            raise RuntimeError(f"complete accumulated original endpoint image has {len(out)} terms; limit {max_terms}")
        if progress and index % 10000 == 0:
            print("original endpoint", index, len(out), flush=True)
    return out


def from_diagrams(poly):
    out = {}
    for diagram, value in poly.items():
        sign, words = diagram_words(diagram)
        if sign:
            add(out, words, sign * value)
    return out


@lru_cache(maxsize=65536)
def center_word(word):
    physical = sum(letter not in (AUXILIARY_Y, AUXILIARY_H) for letter in word)
    result = {}
    for choices in product((False, True), repeat=physical):
        choice = iter(choices)
        extracted, rest, coefficient = [], [], Fraction(1)
        for letter in word:
            central = letter not in (AUXILIARY_Y, AUXILIARY_H) and next(choice)
            if central:
                coefficient *= Fraction(-((-1)**(parity(letter) * word_parity(rest))), 2)
                extracted.append((letter,))
            else:
                rest.append(letter)
        sign, key = canonical_product((*extracted, tuple(rest)))
        if sign:
            add(result, key, sign * coefficient)
    return tuple(result.items())


def multiply(left, right):
    out = {}
    for a, c in left.items():
        for b, value in right.items():
            sign, words = canonical_product(a + b)
            if sign:
                add(out, words, c * value * sign)
    return out


def center(poly, max_terms=None, progress=False):
    out = {}
    for index, (words, coefficient) in enumerate(poly.items()):
        term = {(): coefficient}
        for word in words:
            term = multiply(term, dict(center_word(word)))
        extend(out, term)
        if max_terms is not None and len(out) > max_terms:
            raise RuntimeError(f"complete accumulated centred expansion has {len(out)} terms; limit {max_terms}")
        if progress and index % 5000 == 0:
            print("centred expansion", index, len(out), flush=True)
    return out


@lru_cache(maxsize=131072)
def center_word_type(word, selected):
    result = {}
    for choices in product((False, True), repeat=word.count(selected)):
        choice = iter(choices)
        extracted, rest, coefficient = [], [], Fraction(1)
        for letter in word:
            central = letter == selected and next(choice)
            if central:
                coefficient *= Fraction(-((-1)**(parity(letter) * word_parity(rest))), 2)
                extracted.append((letter,))
            else:
                rest.append(letter)
        sign, key = canonical_product((*extracted, tuple(rest)))
        if sign:
            add(result, key, sign * coefficient)
    return tuple(result.items())


def center_by_type(poly, max_terms=None, progress=False):
    """The same full affine substitution, collecting after each field species."""
    letters = sorted({a for words in poly for word in words for a in word
                      if a not in (AUXILIARY_Y, AUXILIARY_H)})
    actual = dict(poly)
    for selected in letters:
        out = {}
        for words, coefficient in actual.items():
            term = {(): coefficient}
            for word in words:
                term = multiply(term, dict(center_word_type(word, selected)))
            extend(out, term)
            if max_terms is not None and len(out) > max_terms:
                raise RuntimeError(f"complete field-{selected} substitution has {len(out)} terms; limit {max_terms}")
        actual = out
        center_word_type.cache_clear()
        if progress:
            print("complete original field subtraction", selected, len(actual), flush=True)
    return actual


def classical(poly, max_terms=None, progress=False):
    out = {}
    for index, (words, coefficient) in enumerate(poly.items()):
        previous = 0
        for position, word in enumerate(words):
            local = previous
            for cut, letter in enumerate(word):
                if letter not in (AUXILIARY_Y, AUXILIARY_H):
                    for value, pair in ALG.Q[letter]:
                        replaced = word[:cut] + pair + word[cut+1:]
                        sign, key = canonical_product(words[:position] + (replaced,) + words[position+1:])
                        if sign:
                            add(out, key, coefficient * value * sign * (-1)**local)
                local ^= parity(letter)
            previous ^= word_parity(word)
        if max_terms is not None and len(out) > max_terms:
            raise RuntimeError(f"complete accumulated classical differential has {len(out)} terms; limit {max_terms}")
        if progress and index % 5000 == 0:
            print("classical differential", index, len(out), flush=True)
    return out

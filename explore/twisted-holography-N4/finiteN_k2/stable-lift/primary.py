"""The three parts of Choi et al. (3.30) and their ordered fundamental traces."""

from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "threshold"))
from boundary import (  # noqa: E402
    ALG,
    BETA,
    BETA_SIGN,
    GAMMA,
    INDEX,
    add,
    multiply,
    trace_product,
)
from holography.uN_q0 import sort_sign_gens  # noqa: E402

FIELD_STRENGTH = INDEX[(1, 2, 3)]
PERMS = tuple(
    (
        indices,
        (-1) ** sum(i > j for p, i in enumerate(indices) for j in indices[p + 1 :]),
    )
    for indices in permutations(range(3))
)


def ordered_trace(polynomial, weight, *factors):
    """Each signed letter is (index, sign in the increasing theta basis)."""
    words = []
    for factor in factors:
        word = []
        for letter, sign in factor:
            word.append(letter)
            weight *= sign
        sign, canon = ALG.canon_cyclic(tuple(word))
        if not sign:
            return
        words.append(canon)
        weight *= sign
    sign, key = sort_sign_gens(words, ALG)
    if sign:
        add(polynomial, {key: sign * weight})


def source_terms():
    phi = tuple((letter, 1) for letter in GAMMA)
    psi = tuple(zip(BETA, BETA_SIGN))
    f = (FIELD_STRENGTH, 1)
    square, base, middle, top = {}, {}, {}, {}
    ordered_trace(square, 2, (f, f))
    # The Pauli components of beta equal i*psi; X_123 has the components of f.
    for (c1, c2, c3), sign in PERMS:
        for i, j in product(range(3), repeat=2):
            ordered_trace(
                base,
                -16 * sign,
                (phi[i], psi[c1]),
                (phi[j], psi[c2]),
                (psi[i], psi[j], psi[c3]),
            )
        for (b1, b2, b3), sign_b in PERMS:
            for i in range(3):
                ordered_trace(
                    middle,
                    32 * sign * sign_b,
                    (f, psi[b1]),
                    (phi[i], psi[c1]),
                    (psi[b2], psi[c2]),
                    (psi[i], psi[b3], psi[c3]),
                )
            for (a1, a2, a3), sign_a in PERMS:
                ordered_trace(
                    top,
                    Fraction(-8, 9) * sign * sign_b * sign_a,
                    (psi[a1], psi[b1], psi[c1]),
                    (psi[a2], psi[b2], psi[c2]),
                    (psi[a3], psi[b3], psi[c3]),
                )
    return square, base, middle, top


def entries(terms, differentiate=False):
    out = {}
    for words, c in terms.items():
        add(out, trace_product(words, differentiate), c)
    return out


def primary_checks():
    terms = source_terms()
    square, base, middle, top = map(entries, terms)
    d_square, d_base, d_middle, d_top = (entries(t, True) for t in terms)
    assert square and base and middle and len(top) == 1
    assert not d_base and d_square and d_middle and d_top
    variation = multiply(d_square, base)
    add(variation, d_middle)
    add(variation, d_top)
    assert not variation
    assert not multiply(d_square, top)
    mixed = multiply(d_square, middle)
    assert mixed
    add(mixed, multiply(square, d_top), Fraction(2, 3))
    assert not mixed
    state = multiply(square, base)
    add(state, middle)
    add(state, top)
    return dict(
        trace_terms=[len(t) for t in terms],
        component_terms=[len(p) for p in (square, base, middle, top)],
        level_36_components=len(state),
        scalar_free_coefficient=str(next(iter(top.values()))),
        all_order_residuals=[0, 0, 0, 0],
    )


if __name__ == "__main__":
    print(primary_checks())


def trace_multiply(left, right):
    out = {}
    for words, c in left.items():
        for other, weight in right.items():
            sign, term = sort_sign_gens(words + other, ALG)
            if sign:
                add(out, {term: c * weight * sign})
    return out


def centered_word(word):
    """Expand Tr((X-Tr(X)/2)...); extract odd central factors in their original order."""
    result = {}
    for choices in product((False, True), repeat=len(word)):
        singles, rest = [], []
        weight = Fraction(1)
        for central, letter in zip(choices, word):
            if central:
                weight *= Fraction(-((-1) ** (ALG.par[letter] * ALG.pword(rest))), 2)
                singles.append((letter,))
            else:
                rest.append(letter)
        if rest:
            sign, cyclic = ALG.canon_cyclic(tuple(rest))
            if not sign:
                continue
            weight *= sign
            singles.append(cyclic)
        else:
            weight *= 2
        sign, key = sort_sign_gens(singles, ALG)
        if sign:
            add(result, {key: sign * weight})
    return result


def centered_level_36():
    square, base, middle, top = source_terms()
    source = trace_multiply(square, base)
    add(source, middle)
    add(source, top)
    table = {w: centered_word(w) for words in source for w in words}
    out = {}
    for words, c in source.items():
        poly = {(): c}
        for w in words:
            poly = trace_multiply(poly, table[w])
        add(out, poly)
    return out


if __name__ == "__main__":
    print(primary_checks())

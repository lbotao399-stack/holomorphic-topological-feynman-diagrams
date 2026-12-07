"""Primitive length-seven classes and the scalar-free component of their top descendant."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "threshold"))
from boundary import (  # noqa: E402
    ALG,
    EVAL,
    GAMMA,
    INDEX,
    KEYS,
    add,
    invariant_generators,
    pack,
    rank_mod,
    threshold_words,
    trace_product,
)
from brane import BG  # noqa: E402
from holography.bg_supertranslations import Supertranslations  # noqa: E402

BMN = Supertranslations(BG, KEYS)


def trace_derivative(value, direction, translations=BMN):
    out = {}
    odd = translations.parity(direction)
    for words, c in value.items():
        prefix = 0
        for i, word in enumerate(words):
            for new, weight in translations.word(word, direction):
                key = words[:i] + (new,) + words[i + 1 :]
                add(out, {key: (-1) ** (odd * prefix) * weight * c})
            prefix += translations.bg.alg.pword(word)
    return out


def components(value, differential=False):
    out = {}
    for words, c in value.items():
        add(out, trace_product(words, differentiate=differential), c)
    return out


def odd_ranks():
    """All weights in lengths two through five, before choosing a flavour charge."""
    chains, images = defaultdict(rank_mod.SpanQ), defaultdict(rank_mod.SpanQ)
    pairs, triples = invariant_generators(2), invariant_generators(3)
    for length, initials, count in (
        (2, [()], 1),
        (3, [(w,) for w in triples], 0),
        (4, [()], 2),
        (5, [(w,) for w in triples], 1),
    ):
        for initial in initials:
            for other in combinations_with_replacement(pairs, count):
                words = initial + other
                weight = ALG.wword(sum(words, ()))[:3]
                value = trace_product(words)
                if value and chains[length, weight].add(value):
                    images[length, weight].add(trace_product(words, differentiate=True))
    total = {}
    for n in (3, 5):
        keys = {w for length, w in chains if length == n} | {
            w for length, w in images if length == n - 1
        }
        counts = [
            [chains[n, w].dim(), images[n - 1, w].dim(), images[n, w].dim()]
            for w in sorted(keys)
        ]
        assert all(m == incoming + outgoing for m, incoming, outgoing in counts)
        total[n] = dict(
            weights=len(keys),
            cochains=sum(k[0] for k in counts),
            incoming=sum(k[1] for k in counts),
            outgoing=sum(k[2] for k in counts),
        )
    return total


def component_derivative(poly, direction):
    """Act on individual independent matrix entries, without differentiating any trace word."""
    out = {}

    def parity(variable):
        return ALG.par[variable[0]]

    for variables, c in poly.items():
        before = 0
        for pos, (letter, i, j) in enumerate(variables):
            indices = KEYS[letter][2]
            if direction not in indices:
                # Right insertion gives the same coefficient as the ordered left derivative.
                sign = (-1) ** (before + sum(k > direction for k in indices))
                target = INDEX[tuple(sorted((*indices, direction)))]
                moved = (*variables[:pos], (target, i, j), *variables[pos + 1 :])
                sg, term = rank_entry(moved, parity)
                if sg:
                    add(out, {term: sg * sign * c})
            before += ALG.par[letter]
    return out


def rank_entry(entries, parity):
    odd = [e for e in entries if parity(e)]
    if len(set(odd)) != len(odd):
        return 0, ()
    inversions = sum(x > y for i, x in enumerate(odd) for y in odd[i + 1 :])
    return (-1) ** inversions, tuple(sorted(entries))


def spectra():
    base = {}
    entry_base = {}
    for c, w in threshold_words():
        add(base, {w: c})
        add(entry_base, EVAL.mono(w), c)
    rows = []
    for degree in range(4):
        for directions in combinations((1, 2, 3), degree):
            formal = base
            entry = entry_base
            for i in directions:
                formal = trace_derivative(formal, i)
                entry = component_derivative(entry, i)
            canonical = components(formal)
            assert canonical and not components(formal, differential=True)
            assert canonical == {pack(m): c for m, c in entry.items()}
            scalar_free = {
                m: c for m, c in entry.items() if not any(a in GAMMA for a, _, _ in m)
            }
            if degree == 3:
                assert scalar_free
                witness = min(scalar_free)
            rows.append(
                dict(
                    directions=directions,
                    weight=[4 + int(i in directions) for i in (1, 2, 3)],
                    component_terms=len(entry),
                    scalar_free_terms=len(scalar_free),
                )
            )
    return rows, dict(variables=witness, coefficient=scalar_free[witness])

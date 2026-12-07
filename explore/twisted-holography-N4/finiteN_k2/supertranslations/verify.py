"""Replay the relative symmetry, the descended brane representatives and their boundary images."""

import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import json

from boundary_checks import BMN, EVAL, HERE, component_derivative, odd_ranks, spectra
from boundary import KEYS, add
from brane import BGk, M, MM, P, R, T, action, assemble
from holography.bg_supertranslations import Supertranslations
from holography.bg_words import n4_letters
from jet_checks import jet_checks


def differential(bg, poly):
    out = action(bg, poly, "Q")
    add(out, action(bg, poly, "Delta"))
    return out


def relation(bg, operator, poly):
    result = {}
    for mono, c in poly.items():
        add(result, bg.rho(operator, mono), c)
    return result


def operator_checks():
    checks = Counter()
    alg, keys = n4_letters(12)
    # Up to two translations of a level-six letter stay in the level-twelve algebra.
    letters = [
        letter
        for letter, (m, n, subset) in enumerate(keys)
        if 3 * (m + n) + 2 * len(subset) <= 6
    ]
    directions = (1, 2, 3, "z1", "z2")
    for k in (1, 2):
        bg = BGk(alg, k)
        translations = Supertranslations(bg, keys)
        move = translations.apply
        generators = [(T, (letter,), 0, 0) for letter in letters]
        generators += [
            (kind, (letter,), u, v)
            for kind in (M, P, MM, R)
            for letter in letters
            for u, v in product(range(k), repeat=2)
        ]
        generators += [(M, (), u, v) for u, v in product(range(k), repeat=2)]
        relative = [
            (kind, (), u, v)
            for kind in (P, MM, R)
            for u, v in product(range(k), repeat=2)
        ]
        for g in generators:
            original = {(g,): 1}
            dg = differential(bg, original)
            for i in directions:
                h = translations.parity(i)
                moved = move(original, i)
                residual = differential(bg, moved)
                add(residual, move(dg, i), -((-1) ** h))
                assert not residual, (k, g, i, residual)
                checks["differential_on_generators"] += 1
                for op in relative:
                    left = relation(bg, op, moved)
                    right = move(relation(bg, op, original), i)
                    add(left, right, -((-1) ** (h * (bg.par(op) + 1))))
                    assert not left, (k, g, op, i, left)
                    checks["relative_actions"] += 1
            for i, j in combinations_with_replacement(directions, 2):
                h, t = translations.parity(i), translations.parity(j)
                if i == j and not h:
                    continue
                both = move(move(original, j), i)
                add(both, move(move(original, i), j), -((-1) ** (h * t)))
                assert not both, (k, g, i, j, both)
                checks[
                    ("even_commutators", "mixed_commutators", "odd_anticommutators")[
                        h + t
                    ]
                ] += 1
        for a, b in product((M, P, MM, R), repeat=2):
            factors = (
                (a, (letters[0], letters[-1]), 0, k - 1),
                (b, (letters[3],), k - 1, 0),
            )
            sign, mono = bg.canon(factors)
            sample = {mono: sign}
            for i in directions:
                residual = differential(bg, move(sample, i))
                add(
                    residual,
                    move(differential(bg, sample), i),
                    -((-1) ** translations.parity(i)),
                )
                assert not residual, (k, a, b, i, residual)
                checks["differential_on_products"] += 1
    return dict(checks)


def image(poly):
    """Full Berezin projection on traceless colour at one auxiliary flavour."""
    result = {}
    for mono, c in poly.items():
        if any(t in (P, MM, R) for t, *_ in mono):
            continue
        assert [(w, a, b) for t, w, a, b in mono if t == M] == [((), 0, 0)] * 2
        add(result, EVAL.mono(tuple(w for t, w, *_ in mono if t == T)), 2 * c)
    return result


def representatives():
    base, base_witness = assemble()
    level_zero = {
        m: c for m, c in base.items() if not any(g[0] in (P, MM, R) for g in m)
    }
    base_image = image(level_zero)
    projections = []
    for n in range(1, 4):
        for directions in combinations((1, 2, 3), n):
            top, physical = level_zero, base_image
            for direction in directions:
                top = BMN.apply(top, direction, endpoints=False)
                physical = component_derivative(physical, direction)
            assert image(top) == physical
            projections.append(
                dict(
                    directions=directions,
                    antifield_zero_terms=len(top),
                    berezin_terms=len(physical),
                )
            )
    holomorphic_algebra, keys = n4_letters(9)
    assert keys[: len(KEYS)] == KEYS
    holomorphic = Supertranslations(BGk(holomorphic_algebra, 1), keys)
    full = {}
    for direction, translations in ((1, BMN), ("z1", holomorphic)):
        bg = translations.bg
        cycle = translations.apply(base, direction)
        witness = translations.apply(base_witness, direction)
        derivative = differential(bg, cycle)
        before = len(derivative)
        add(derivative, relation(bg, (R, (), 0, 0), witness))
        assert before and not derivative
        layers = Counter(sum((0, 0, 1, 1, 2)[g[0]] for g in m) for m in cycle)
        full[str(direction)] = dict(
            terms_by_antifield_degree=dict(sorted(layers.items())),
            relation_terms=len(witness),
            d_before_quotient=before,
            residual=len(derivative),
        )
    return dict(projections=projections, full_descendants=full)


def replay():
    rows, witness = spectra()
    witness["variables"] = [
        [list(KEYS[a][2]), i, j] for a, i, j in witness["variables"]
    ]
    print(
        "Eight independent matrix-entry calculations:",
        [r["component_terms"] for r in rows],
        flush=True,
    )
    ops = operator_checks()
    print("Relative operator identities:", ops, flush=True)
    jets = jet_checks()
    print("Jet specialization:", jets, flush=True)
    graded = odd_ranks()
    lifts = representatives()
    print("Full brane descendants:", lifts["full_descendants"], flush=True)
    return dict(
        boundary=rows,
        top_scalar_free_coefficient=witness,
        odd_length_ranks=graded,
        operator_checks=ops,
        jet_specialization=jets,
        brane=lifts,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    path = HERE / "checks.json"
    data = json.dumps(replay(), indent=2) + "\n"
    if options.write:
        path.write_text(data)
    elif data != path.read_text():
        raise ArithmeticError("The brane supertranslation certificate differs.")

"""Exact frame proof, curved compactification and signed controls. Run with Python 3."""

import argparse
import json
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
from random import Random

from completion import (
    five_potentials_times_five, one_potential, three_potentials,
    two_form_differential, vector_differential,
)
from flat_vertex import (
    coefficient, cubic_terms, dot, raised_four_form, random_covector,
    scaled, total, trace_coefficient, transverse_wave, verify_flat, volume,
)


FRAME = [tuple(int(i == j) for i in range(5)) for j in range(5)]


def conserved_frame(count):
    momenta = FRAME[:count - 1]
    return [*momenta, scaled(-1, total(*momenta))]


def transverse_basis(momentum):
    return [v for v in FRAME if not dot(momentum, v)]


def ward_frame():
    momenta = conserved_frame(6)
    result = {}
    for vector_count, vertex, previous, multiplier in [
        (5, one_potential, None, 1),
        (3, three_potentials, one_potential, 1),
        (1, five_potentials_times_five, three_potentials, 5),
    ]:
        bases = [transverse_basis(p) for p in momenta[:vector_count]]
        bases += [FRAME] * (6 - vector_count)
        checked = nonzero = 0
        for polarizations in product(*bases):
            waves = list(zip(momenta, polarizations))
            vectors, potentials = waves[:vector_count], waves[vector_count:]
            action, brackets = vector_differential(vertex, vectors, potentials)
            insertion = (multiplier * two_form_differential(previous, vectors, potentials)
                         if previous else 0)
            assert action + brackets + insertion == 0, (waves, action, brackets, insertion)
            nonzero += bool(insertion if previous else action)
            checked += 1
        assert nonzero
        result[str(vector_count)] = {"frame_components": checked, "nonzero_cancellations": nonzero}
    return result


def gauge_frame():
    momenta = conserved_frame(5)
    result = {}
    for vector_count, vertex in [(4, one_potential), (2, three_potentials),
                                  (0, five_potentials_times_five)]:
        bases = [transverse_basis(p) for p in momenta[:vector_count]]
        bases += [FRAME] * (4 - vector_count)
        checked = 0
        for polarizations in product(*bases):
            waves = list(zip(momenta, [*polarizations, momenta[-1]]))
            assert vertex(waves[:vector_count], waves[vector_count:]) == 0
            checked += 1
        result[str(vector_count)] = checked
    return result


def curved_charge():
    # Coefficients are on the oriented fundamental classes of the two K3 factors.
    # From the splitting principle: p1(K3) = -2 c2(K3), integral c2 = 24.
    p1_k3 = -2 * 24
    p1_squared = 2 * p1_k3 ** 2
    p2 = p1_k3 ** 2
    x8 = Fraction(p1_squared - 4 * p2, 192)
    assert x8 == Fraction(-24 ** 2, 24) == -24
    fluxes = []
    for pairs in (0, 1, 3):
        # -2 times the diagonal intersection matrix on disjoint exceptional curves.
        u = [1, -1]
        v = [1, -1] * pairs
        u_square = -2 * dot(u, u)
        v_square = -2 * dot(v, v)
        flux_charge = Fraction(u_square * v_square, 2)
        membranes = -x8 - flux_charge
        assert sum(u) == sum(v) == 0 and membranes >= 0
        assert 24 ** 2 - 12 * u_square * v_square == 24 * membranes
        fluxes.append({"exceptional_pairs_on_second_K3": pairs, "flux_charge": int(flux_charge),
                       "wrapped_membranes": int(membranes)})
    assert [s["wrapped_membranes"] for s in fluxes] == [24, 16, 0]
    return {"p1_squared": p1_squared, "p2": p2, "X8": int(x8), "fluxes": fluxes}


def signed_control():
    momenta = conserved_frame(6)
    vectors = list(zip(momenta[:3], [FRAME[1], FRAME[2], FRAME[0]]))
    forms = list(zip(momenta[3:], [FRAME[0], FRAME[3], FRAME[1]]))
    individual = cubic_terms(vectors, forms)
    action, brackets = vector_differential(three_potentials, vectors, forms)
    assert individual == [0, -1, 0]
    assert sum(individual) == two_form_differential(one_potential, vectors, forms)
    assert action + brackets == 1
    return {"two_form_insertions": individual, "dual_form_action": action,
            "vector_brackets": brackets}


def eight_input_control():
    momenta = FRAME + [total(FRAME[0], FRAME[4]), total(FRAME[0], FRAME[1])]
    vectors = [FRAME[i] for i in (1, 4, 3, 0, 3, 2, 4)]
    waves = list(zip(momenta, vectors))
    assert all(not dot(p, u) for p, u in waves)
    covector = FRAME[3]
    nonzero = {}
    for slots in combinations(range(7), 4):
        inside = [waves[i] for i in slots]
        momenta_in = [p for p, u in inside]
        current = scaled(trace_coefficient(inside), raised_four_form(momenta_in))
        # Independently read out the same current by varying the five marked components.
        assert current == tuple(coefficient(e, inside) for e in FRAME)
        outside = [w for i, w in enumerate(waves) if i not in slots]
        shuffle = (-1) ** (sum(slots) - 6)
        term = shuffle * coefficient(covector, [(total(*momenta_in), current), *outside])
        if term:
            nonzero[" ".join(str(i + 1) for i in slots)] = term
    assert nonzero == {"3 4 6 7": 1}
    return {"unshuffles": 35, "nonzero_terms": nonzero}


def dense_checks():
    # Recover the last coefficient by its unsimplified 120-term polarization.
    rng = Random(250602246)
    nonzero = 0
    for _ in range(12):
        qs = [random_covector(rng) for _ in range(4)]
        forms = [(q, random_covector(rng)) for q in [*qs, scaled(-1, total(*qs))]]
        raw = 0
        for ordered in permutations(forms):
            q, c = zip(*ordered)
            raw += volume(*q[:4], c[0]) * volume(*q[:4], c[1]) * volume(q[2], q[3], *c[2:])
        value = five_potentials_times_five([], forms)
        assert 4 * value == -raw
        nonzero += bool(value)
        for count, vertex, previous, factor in [
            (3, three_potentials, one_potential, 1),
            (1, five_potentials_times_five, three_potentials, 5),
        ]:
            vectors = [transverse_wave(rng) for _ in range(count)]
            qs = [random_covector(rng) for _ in range(5 - count)]
            last = scaled(-1, total(*(p for p, u in vectors), *qs))
            forms = [(q, random_covector(rng)) for q in [*qs, last]]
            assert sum(vector_differential(vertex, vectors, forms)) == (
                -factor * two_form_differential(previous, vectors, forms))
    assert nonzero
    return {"polarizations_of_last_vertex": 12, "nonzero_values": nonzero,
            "additional_mixed_ward_identities": 24}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with the recorded certificate")
    args = parser.parse_args()
    result = {"compactification": curved_charge(), "curvature_symbol": verify_flat(),
              "signed_control": signed_control(), "eight_input_self_composition": eight_input_control(),
              "ward_frame": ward_frame(), "exact_form_frame": gauge_frame(), "dense_checks": dense_checks()}
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert encoded == Path(__file__).with_name("checks.json").read_text()
        print("All curvature, flux and polarized master-equation coefficients agree.")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()

"""Complete first level-36 endpoint primitive from rank-two trace identities.

Default: replay the entire archived endpoint, flavour reconstruction and
original-matrix residual. --rebuild regenerates the exact rational trace
factorizations. It does not solve any subsequent physical descent column.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, permutations
import json
from math import prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from primary import source_terms, trace_multiply, add as add_polynomial, centered_level_36
from boundary import KEYS, INDEX
from descent import classical, trace_chain, collect, endpoint
from polarized import alternating, minor_primitive, cycles, extend, delta
import original_words


def seed():
    square, base, middle, top = source_terms()
    out = trace_multiply(square, base)
    add_polynomial(out, middle)
    add_polynomial(out, top)
    return out


def apply_centered_trace_definition(poly):
    """Tr(X-Tr(X)I/2)=0 at Tr(I)=2; no meson word is removed."""
    return {key: value for key, value in poly.items() if not any(
        len(loop) == 1 and key[2][loop[0]] == "x" for loop in cycles(key[1]))}


def relation(key, slots, primitive=False):
    letters, permutation, marks = key
    assert set(marks) == {"x"}
    source = minor_primitive(3, 2) if primitive else alternating("xxx")
    out = {}
    for (order, tags), coefficient in source.items():
        moved, decorated = list(permutation), list(marks)
        for i, row in enumerate(slots):
            moved[row] = permutation[slots[order[i]]]
            decorated[row] = tags[i]
        collect(out, letters, tuple(moved), "".join(decorated), coefficient)
    return apply_centered_trace_definition(out)


def factor(target):
    """Sparse exact elimination, keeping a full relation certificate."""
    target, proof, basis, relations, seen = dict(target), {}, {}, [], set()
    queue = sorted(target, reverse=True)

    def reduce(row, certificate):
        while row:
            pivot = max(row)
            if pivot not in basis:
                break
            image, coefficients = basis[pivot]
            coefficient = row[pivot]
            extend(row, image, -coefficient)
            extend(certificate, coefficients, -coefficient)

    while target:
        reduce(target, proof)
        if not target:
            break
        key = max(target)
        if key in seen:
            if not queue:
                raise ArithmeticError("the complete relation search has not found a primitive")
            key = queue.pop(0)
            if key in seen:
                continue
        seen.add(key)
        for slots in combinations(range(len(key[0])), 3):
            row = relation(key, slots)
            if not row:
                continue
            index = len(relations)
            relations.append((key, slots))
            certificate = {index: Fraction(1)}
            queue.extend(child for child in row if child not in seen)
            reduce(row, certificate)
            if row:
                pivot = max(row)
                coefficient = Fraction(row[pivot])
                basis[pivot] = ({key: value / coefficient for key, value in row.items()},
                                {key: value / coefficient for key, value in certificate.items()})
        queue = sorted(set(queue), reverse=True)
    primitive = {}
    for index, coefficient in proof.items():
        key, slots = relations[index]
        extend(primitive, relation(key, slots, primitive=True), -coefficient)
    return primitive, {"generators": len(seen), "relations": len(relations),
                       "basis_rows": len(basis), "used_relations": len(proof),
                       "primitive_terms": len(primitive)}


def flavour_maps(letters):
    tables = []
    for permutation in permutations((1, 2, 3)):
        table = {}
        for letter in letters:
            moved = [permutation[i-1] for i in KEYS[letter][2]]
            sign = (-1)**sum(a > b for i, a in enumerate(moved) for b in moved[i+1:])
            table[letter] = INDEX[tuple(sorted(moved))], sign
        tables.append((permutation, table))
    return tables


def move(poly, table):
    out = {}
    for (letters, permutation, marks), coefficient in poly.items():
        collect(out, tuple(table[letter][0] for letter in letters), permutation, marks,
                coefficient * prod(table[letter][1] for letter in letters))
    return out


def unpack(rows):
    return {(tuple(letters), tuple(permutation), marks): Fraction(coefficient)
            for letters, permutation, marks, coefficient in rows}


def pack(poly):
    return [[list(letters), list(permutation), marks, str(coefficient)]
            for (letters, permutation, marks), coefficient in sorted(poly.items())]


def compute(rebuild=False):
    residual = apply_centered_trace_definition(classical(trace_chain(seed())))
    groups = defaultdict(dict)
    for key, coefficient in residual.items():
        groups[tuple(sorted(key[0]))][key] = Fraction(coefficient)
    tables = flavour_maps(set(sum((key[0] for key in residual), ())))
    for _, table in tables:
        assert move(residual, table) == residual
    path = HERE / "first-endpoint-polarized.json.gz"
    if rebuild:
        primitive = {}
        seen, orbits = set(), []
        for index, group in enumerate(sorted(groups, key=lambda group: len(groups[group]))):
            if group in seen:
                continue
            result, certificate = factor(groups[group])
            assert apply_centered_trace_definition(endpoint(result, delta, 3, 2)) == groups[group]
            orbit = []
            for _, table in tables:
                target = tuple(sorted(table[letter][0] for letter in group))
                if target in seen:
                    continue
                translated = move(result, table)
                assert apply_centered_trace_definition(endpoint(translated, delta, 3, 2)) == groups[target]
                extend(primitive, translated)
                seen.add(target)
                orbit.append(target)
            orbits.append(dict(index=index, orbit=orbit, **certificate))
            print("complete orbit", index, len(primitive), flush=True)
        document = {"primitive": pack(primitive), "receipts": orbits}
        with gzip.open(path, "wt") as stream:
            json.dump(document, stream)
    else:
        with gzip.open(path, "rt") as stream:
            document = json.load(stream)
        primitive = unpack(document["primitive"])

    # Independently reconstruct every actual coefficient from eight orbits.
    rebuilt, seen = {}, set()
    for row in document["receipts"]:
        representative = tuple(row["orbit"][0])
        source = {key: value for key, value in primitive.items()
                  if tuple(sorted(key[0])) == representative}
        assert len(source) == row["primitive_terms"]
        for _, table in tables:
            target = tuple(sorted(table[letter][0] for letter in representative))
            if target in seen:
                continue
            extend(rebuilt, move(source, table))
            seen.add(target)
    assert rebuilt == primitive and seen == set(groups)
    assert len(primitive) == 174084 and len(groups) == 28 and len(document["receipts"]) == 8
    assert all(key[2].count("h") == 1 and key[2].count("y") <= 2 for key in primitive)
    image = endpoint(primitive, delta, 3, 2)
    filtered = apply_centered_trace_definition(image)
    assert filtered == residual
    # Every omitted term contains the literally zero trace of a centred letter.
    assert all(not original_words.center_word((letter,)) for letter in tables[0][1])
    original = original_words.center_by_type(original_words.from_diagrams(filtered))
    expected = original_words.from_diagrams(classical(trace_chain(centered_level_36())))
    assert original == expected and len(original) == 7222
    return {"physical_rank": 2, "auxiliary_flavours": 3,
            "seed_trace_terms": 105, "complete_original_seed_trace_terms": 633,
            "centred_endpoint_target_terms": len(residual),
            "complete_original_endpoint_target_terms": len(original),
            "complete_primitive_terms": len(primitive),
            "complete_original_multiset_blocks": len(groups),
            "complete_flavour_orbits": len(document["receipts"]),
            "flavour_actions": [{"permutation": order,
                                 "letter_and_sign_map": [[a, *table[a]] for a in sorted(table)]}
                                for order, table in tables],
            "original_endpoint_image_before_literal_trace_zero": len(image),
            "endpoint_residual_terms": 0,
            "inverse_meson_degree_at_most": 2,
            "determinant_vacuum": "det(m)^2",
            "first_column_sign": "C1 = minus the archived positive endpoint primitive",
            "complete_level36_lift": False, "new_score_credit": "0"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--write-checks", action="store_true")
    args = parser.parse_args()
    result = compute(args.rebuild)
    encoded = json.loads(json.dumps(result))
    path = HERE / "first-endpoint-checks.json"
    if args.write_checks:
        path.write_text(json.dumps(encoded, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == encoded
    print("PASS: complete first endpoint, all 28 blocks, eight flavour orbits, and all 7222 original residual coefficients.")

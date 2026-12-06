"""Construct exact spin-five lifts at zero Chern--Simons level.

Each entry records its classical coordinates on the archived cohomology
basis and its N_2 correction on the archived monomial basis. Verify the
two coefficients of the cochain equation over Q. Higher terms vanish by
the number of dual fields proved in Section 4 of the manuscript.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "explore/taxonomy/higher-order-completion/gl2_jw20.json"
CERTIFICATE = HERE.parent / "verification/closed_lifts.json"


def add(dest, key, value):
    new = dest.get(key, 0) + value
    if new:
        dest[key] = new
    else:
        dest.pop(key, None)


def polynomial(items):
    return {tuple(map(tuple, word)): Fraction(c) for word, c in items}


def columns(sector, rows):
    reps = sector.get("representatives", [])
    matrix = sp.zeros(rows, len(reps))
    for column, rep in enumerate(reps):
        for i, c in rep["cohomology_coordinates"]:
            matrix[i, column] = sp.Rational(c)
    return matrix


def degree(word):
    return sum(name in ("B","s0") for name, _, _ in word)


def build():
    archive = json.loads(ARCHIVE.read_text())
    sectors = {(s["Rw"],s["antifields"]): s for s in archive["sectors"]}
    entries, support = [], Counter()
    for (r,a), source in sorted(sectors.items()):
        n = source["cohomology_dimension"]
        if not n:
            continue
        target = sectors.get((r+4,a-2), {})
        outgoing = columns(source, target.get("cohomology_dimension",0))
        incoming = columns(sectors.get((r-4,a+2),{}),n)
        assert (outgoing * incoming).is_zero_matrix
        cycles = outgoing.nullspace()
        candidates = incoming.columnspace() + cycles
        if not candidates:
            continue
        _, chosen = sp.Matrix.hstack(*candidates).rref()
        for index in chosen:
            if index < incoming.rank():
                continue
            assert a <= 3
            lift = candidates[index]
            first, correction, image = {}, {}, {}
            for j, c in enumerate(lift):
                if not c:
                    continue
                c = Fraction(c)
                rep = source["representatives"][j]
                for word, value in polynomial(rep["polynomial"]).items():
                    add(first, word, c*value)
                for word, value in polynomial(rep["Q2_image"]).items():
                    add(image, word, c*value)
                for k, q in rep["boundary_preimage_coordinates"]:
                    add(correction, k, -c*Fraction(q))
            assert first and all(degree(word)==a for word in first)
            classical = {}
            lookup = {tuple(map(tuple,m)): i for i,m in enumerate(source["basis"])}
            for word, coeff in first.items():
                for k,q in source["Q0_columns"][lookup[word]]:
                    add(classical,k,coeff*Fraction(q))
            assert not classical
            for j, coeff in correction.items():
                sector = sectors[(r,a-2)]
                assert degree(sector["basis"][j]) == a-2 <= 1
                for k, q in sector["Q0_columns"][j]:
                    word = tuple(map(tuple,target["basis"][k]))
                    add(image, word, coeff*Fraction(q))
            assert not image
            entries.append({
                "R": r//4, "antifields": a,
                "classical_coordinates": [[j,str(q)] for j,q in enumerate(lift) if q],
                "N2_correction_coordinates": [[j,str(q)] for j,q in sorted(correction.items())],
            })
            support[r//4,a] += 1
    assert len(entries)==32
    return {
        "archive_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "support_by_R_and_antifields": [[r,a,n] for (r,a),n in sorted(support.items())],
        "closed_representatives": entries,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = build()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+"\n")
    elif json.loads(CERTIFICATE.read_text()) != result:
        raise ValueError("The closed lifts disagree with the stored representatives.")
    print("32 independent surviving classes with exact Q0 and two-loop lift equations.")

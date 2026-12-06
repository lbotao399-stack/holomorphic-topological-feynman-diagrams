"""Audit every saved cubature against the original five-loop inputs and Kirchhoff equations."""

from fractions import Fraction
from math import gcd, prod
import json
import random

import sympy

from integrate import (CIRCUITS, HERE, chord_map, coefficients, degree_bounds,
                       gauss, input_cases, lam_dict, orders, sign_dy)


def verify_record(graph, sources, record, moments):
    red, chord = chord_map(graph, sources, record["plan"])
    h = len(sources[0])
    bounds = degree_bounds(chord, h)
    if record["degrees"] != bounds:
        raise ArithmeticError("The Jacobian degree certificate changed.")
    sizes = orders(bounds, moments)
    _, denominator, height = coefficients(chord, bounds, moments)
    if (prod(sizes), denominator, height) != (
            record["nodes_per_prime"], int(record["denominator_bound"]),
            int(record["integer_height_bound"])):
        raise ArithmeticError("Invalid grid or integer bounds.")
    point = red.random_point(random.Random(617))
    intrinsic, original, jac = red.check_point(sources, point)
    sign = (1 if jac > 0 else -1) * graph.sigma()**h * sign_dy(graph.loops, h)
    if not jac or intrinsic != original or record["orientation"] != sign:
        raise ArithmeticError("The projective orientation fails at the additional control point.")

    bare = Fraction(record["bare"])
    values = [bare]
    if moments:
        currents = [[Fraction(v) for v in row] for row in record["original_first_currents"]]
        if len(currents) != graph.ne or any(len(row) != h for row in currents):
            raise ArithmeticError("Incomplete original-edge tensor.")
        for e in graph.cotree():
            values.extend(currents[e])
        full, _ = lam_dict(graph, sources)
        for v, source in full.items():
            for j in range(h):
                divergence = sum((int(u == v) - int(w == v))*currents[e][j]
                                 for e, (u, w) in enumerate(graph.edges))
                if divergence != source[j]*bare:
                    raise ArithmeticError("The archived tensor violates Kirchhoff conservation.")
    integers = [value*denominator for value in values]
    if any(v.denominator != 1 or abs(v) > height for v in integers):
        raise ArithmeticError("The rational answers violate the integer bounds.")
    modulus = 1
    for p, residues in record["raw_cubature_residues"]:
        if not sympy.isprime(p) or gcd(p, modulus*denominator) != 1:
            raise ArithmeticError("Invalid reconstruction prime.")
        if any(gauss(k, p) is None for k in set(sizes)):
            raise ArithmeticError("This prime does not support the Gauss rules.")
        if len(residues) != len(values) or any(not 0 <= r < p for r in residues):
            raise ArithmeticError("Invalid residue vector.")
        if any((sign * denominator * r - int(v)) % p for v, r in zip(integers, residues)):
            raise ArithmeticError("A cubature residue disagrees with the signed answer.")
        modulus *= p
    if modulus <= 2*height:
        raise ArithmeticError("The prime product does not determine the signed integers.")
    return bare


def verify():
    census = json.loads((CIRCUITS/"fiveloop/enum_d3.json").read_text())["twistor"]
    rows = census["tree"] + census["unicyclic"]
    class_b = {i for i, row in enumerate(rows) if row["cls"] == "B"}
    rank_rows = (CIRCUITS/"fiveloop/source_rank/density_certificates.jsonl").read_text().splitlines()
    zeros = {r["index"] for r in map(json.loads, rank_rows)
             if r["family"] == "twistor" and r["density_status"] == "zero"}
    if len(class_b) != 29 or class_b & zeros != {55}:
        raise ArithmeticError("The historical class-B census changed.")
    expected = class_b - zeros
    for label in ("bare", "current"):
        if {p.name for p in HERE.glob(label+"_*.json")} != {f"{label}_{i:03}.json" for i in expected}:
            raise ArithmeticError(f"Incomplete {label} archive.")
    components = equations = 0
    for family, i, graph, sources in input_cases():
        if family != "twistor" or i not in expected:
            continue
        values = []
        for label in ("bare", "current"):
            record = json.loads((HERE/f"{label}_{i:03}.json").read_text())
            if record["index"] != i:
                raise ArithmeticError("A certificate has the wrong graph index.")
            values.append(verify_record(graph, sources, record, label == "current"))
        if values[0] != values[1]:
            raise ArithmeticError("Bare and inserted cubatures disagree.")
        components += graph.ne*len(sources[0])
        equations += graph.nv*len(sources[0])
    series_parallel = {i for i, row in enumerate(rows) if row["cls"] == "SP"}
    covered = len(series_parallel | zeros | class_b)
    print(f"{len(expected)} bare/current pairs, {components} first components, "
          f"{equations} Kirchhoff equations, {covered}/{len(rows)} historical bare kernels.")


if __name__ == "__main__":
    verify()

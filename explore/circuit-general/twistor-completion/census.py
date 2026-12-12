"""Audit original census coverage and the integrity of all newly completed kernels."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import prod

from complete import HERE, SeriesReduction, census, input_cases, reciprocal_plan
from inspection import _prime
from unimodular_height import verify_certificate


def audit():
    original, previous = census()
    sources = {index: (graph, values) for family, index, graph, values in input_cases()
               if family == "twistor"}
    records = []
    observed = set()
    for path in sorted((HERE / "cases").glob("case_[0-9][0-9][0-9].json")):
        row = json.loads(path.read_text())
        index = row["index"]
        if (index in previous or index in observed or index not in sources
                or path.stem != f"case_{index:03}"):
            raise ArithmeticError("A case is duplicated, misnamed or outside the remaining census.")
        observed.add(index)
        reduction = SeriesReduction(*sources[index])
        if (row["original_edges"] != list(map(list, reduction.G.edges))
                or row["full_balanced_sources"] != [[int(value) for value in vector]
                                                    for vector in reduction.full_sources]):
            raise ArithmeticError("A completed case changed its original graph or full sources.")
        certificate = row["height_certificate"]
        verify_certificate(reduction, certificate)
        payload = gzip.decompress(path.with_suffix(".txt.gz").read_bytes())
        values = list(map(int, payload.splitlines()))
        plan = reciprocal_plan(reduction)
        bound = int(certificate["coefficient_bound"])
        primes = row["primes"]
        if (len(values) != row["interpolation_nodes"] or len(values) != plan.lower_set.M
                or sha256(payload).hexdigest() != row["integer_sha256"]
                or sum(bool(value) for value in values) != row["nonzero_coefficients"]
                or str(max(map(abs, values), default=0)) != row["largest_integer_coefficient"]
                or max(map(abs, values), default=0) > bound
                or len(primes) != len(set(primes)) or prod(primes) <= 2*bound
                or any(not _prime(prime) or certificate["denominator"]%prime == 0 for prime in primes)
                or str(prod(primes)) != row["crt_modulus"] or not row["strict_uniqueness"]
                or row["remaining_integrals"] != 0):
            raise ArithmeticError("A full coefficient dictionary or strict reconstruction certificate failed.")
        if any(value and not valid for value, valid in zip(values, plan.support_mask())):
            raise ArithmeticError("A nonzero coefficient violates the complete homogeneous support.")
        expected = {"K4": {"0", "3"}, "W4": {"0", "3", "5"},
                    "W5": {"0", "3", "5", "7"}}[original[index]["core"]]
        if set(row["channels"]) - expected:
            raise ArithmeticError("An unexpected period channel appeared.")
        for value in row["channels"].values():
            Fraction(value)
        records.append({key: row[key] for key in
                        ("index", "core", "interpolation_nodes", "nonzero_coefficients",
                         "integer_sha256", "channels")})
    for path in (HERE / "cases").glob("case_*.txt.gz"):
        # The JSON rename commits a case. During a partial census, a new
        # complete case may arrive after the initial filename snapshot, and a
        # just-written dictionary may still be awaiting its JSON rename.
        if int(path.name[5:8]) not in observed and len(observed) == len(original)-len(previous):
            raise ArithmeticError("An incomplete case dictionary has no corresponding checked record.")
    totals = Counter(row["core"] for row in original)
    old = Counter(original[index]["core"] for index in previous)
    new = Counter(original[index]["core"] for index in observed)
    families = {family: {"total": totals[family], "previously_complete": old[family],
                         "newly_complete": new[family],
                         "remaining": totals[family]-old[family]-new[family]}
                for family in sorted(totals)}
    return {"historical_total": len(original), "previously_complete": len(previous),
            "newly_complete": len(observed),
            "remaining": len(original)-len(previous)-len(observed),
            "family_coverage": families,
            "full_coefficient_slots": sum(row["interpolation_nodes"] for row in records),
            "nonzero_coefficients": sum(row["nonzero_coefficients"] for row in records),
            "cases": records}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = audit()
    path = HERE / "census.json"
    if args.write:
        path.write_text(json.dumps(record, indent=2)+"\n")
    elif record != json.loads(path.read_text()):
        raise ArithmeticError("The completed original census differs from its archived manifest.")
    print(json.dumps({key: value for key, value in record.items() if key != "cases"}, indent=2))

"""Independent coefficient and normalization controls for the new height bound."""
from argparse import ArgumentParser
from fractions import Fraction
from math import prod
from pathlib import Path
import gzip
import json
import sys

from linear_height import coefficient_certificate, check_density

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "fiveloop/source_rank")]
from check import input_cases
from htk.series import SeriesReduction
from test_reciprocal import fixtures, original_reciprocal
from core_numerator import primes_for


def required_primes(reduction, bound):
    modulus, count = 1, 0
    for prime in primes_for(reduction):
        modulus *= prime
        count += 1
        if modulus > 2 * bound:
            return count
    raise ArithmeticError("Prime supply exhausted.")


def checks():
    small = []
    for number, original in enumerate(fixtures()):
        reference = original_reciprocal(original)
        for rational in (False, True):
            reduction = (SeriesReduction(original.G,
                [[value / (component + 2) for component, value in enumerate(row)]
                 for row in original.full_sources]) if rational else original)
            scaling = prod((component + 2) ** original.n for component in range(original.H)) if rational else 1
            certificate = coefficient_certificate(reduction)
            actual = {powers: coefficient / scaling for powers, coefficient in reference.items()}
            for coefficient in actual.values():
                integer = coefficient * certificate["denominator"]
                if integer.denominator != 1 or abs(integer) > int(certificate["coefficient_bound"]):
                    raise ArithmeticError("An independent full original coefficient exceeds the certificate.")
            density = check_density(reduction, [range(1, reduction.G.ne + 1),
                                               [2 + e % 3 for e in range(reduction.G.ne)]])
            small.append({"fixture": number, "rational_sources": rational,
                          "complete_coefficients_checked": len(actual),
                          "denominator": certificate["denominator"],
                          "source_scaling_factor": certificate["source_scaling_factor"],
                          "coefficient_bound": certificate["coefficient_bound"],
                          "density_controls": density})
    zero = SeriesReduction(original.G, [[Fraction(0)] * original.H for _ in original.full_sources])
    zero_certificate = coefficient_certificate(zero)
    if (zero_certificate["constant_columns_independent"]
            or int(zero_certificate["coefficient_bound"]) != 0):
        raise ArithmeticError("Dependent constant columns failed the exact zero certificate.")
    zero_controls = check_density(zero, [range(1, zero.G.ne + 1)])

    cases = {i: (graph, sources) for name, i, graph, sources in input_cases() if name == "twistor"}
    archived = []
    for index in (56, 83, 245, 437):
        reduction = SeriesReduction(*cases[index])
        certificate = coefficient_certificate(reduction)
        path = HERE.parent / "twistor-wheel-periods" / f"case_{index:03}.json"
        record = json.loads(path.read_text())
        integers = list(map(int, gzip.decompress(path.with_suffix(".txt.gz").read_bytes()).splitlines()))
        maximum = max(map(abs, integers))
        if (record["cleared_denominator"] != certificate["denominator"]
                or maximum > int(certificate["coefficient_bound"])):
            raise ArithmeticError("An archived complete coefficient dictionary violates the new bound.")
        archived.append({"index": index, "complete_coefficients_checked": len(integers),
                         "nonzero_coefficients": sum(bool(value) for value in integers),
                         "maximum_integer_coefficient": str(maximum),
                         "old_bound": record["height_bound"],
                         "old_bits": int(record["height_bound"]).bit_length(),
                         "new_bound": certificate["coefficient_bound"],
                         "new_bits": certificate["coefficient_bound_bits"],
                         "old_primes": len(record["primes"]),
                         "new_required_primes": required_primes(reduction, int(certificate["coefficient_bound"])),
                         "density_controls": check_density(reduction, [
                             range(1, reduction.G.ne + 1),
                             [2 + e % 7 for e in range(reduction.G.ne)]])})
    return {"small_complete_polynomials": small, "zero_density_controls": zero_controls,
            "archived_complete_polynomials": archived}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = checks()
    path = HERE / "checks.json"
    if args.write:
        path.write_text(json.dumps(output, indent=2) + "\n")
    elif json.loads(path.read_text()) != output:
        raise ArithmeticError("The independent height controls changed.")
    print("Four complete small polynomials, one zero case, and four complete historical dictionaries agree.")
    for record in output["archived_complete_polynomials"]:
        print(record["index"], f"height {record['old_bits']} -> {record['new_bits']} bits; "
              f"primes {record['old_primes']} -> {record['new_required_primes']}")

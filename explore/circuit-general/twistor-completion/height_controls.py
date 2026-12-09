"""Check every transformed minor identity and full independent coefficient dictionaries."""
from argparse import ArgumentParser
from copy import deepcopy
from fractions import Fraction
import gzip
import json
from math import prod

from complete import HERE, input_cases, SeriesReduction, primes_for
from unimodular_height import coefficient_certificate, verify_certificate
from test_reciprocal import fixtures, original_reciprocal


def required_primes(reduction, bound):
    modulus = 1
    for count,prime in enumerate(primes_for(reduction),start=1):
        modulus *= prime
        if modulus > 2*bound:
            return count
    raise ArithmeticError("Insufficient primes for a strict coefficient certificate.")


def checks():
    small = []
    for number,original in enumerate(fixtures()):
        reference = original_reciprocal(original)
        for rational in (False,True):
            reduction = (SeriesReduction(original.G,
                [[value/(j+2) for j,value in enumerate(row)] for row in original.full_sources])
                if rational else original)
            scaling = prod((j+2)**original.n for j in range(original.H)) if rational else 1
            certificate = coefficient_certificate(reduction)
            verify_certificate(reduction,certificate)
            for value in reference.values():
                integer = value/scaling*certificate["denominator"]
                if integer.denominator!=1 or abs(integer)>int(certificate["coefficient_bound"]):
                    raise ArithmeticError("An independent full small coefficient exceeds the bound.")
            small.append({"fixture":number,"rational_sources":rational,
                          "complete_coefficients":len(reference),"proof":certificate})
    cases = {i:(g,s) for name,i,g,s in input_cases() if name == "twistor"}
    archived = []
    for index in (56,58,83,245,437):
        reduction = SeriesReduction(*cases[index])
        certificate = coefficient_certificate(reduction)
        verify_certificate(reduction,certificate)
        directory = "twistor-linear-height" if index==58 else "twistor-wheel-periods"
        path = HERE.parent / directory / f"case_{index:03}.txt.gz"
        integers = list(map(int,gzip.decompress(path.read_bytes()).splitlines()))
        if max(map(abs,integers))>int(certificate["coefficient_bound"]):
            raise ArithmeticError("An archived complete coefficient dictionary exceeds the proved bound.")
        archived.append({"index":index,"complete_coefficient_slots":len(integers),
                         "nonzero_coefficients":sum(bool(value) for value in integers),
                         "maximum_integer_coefficient":str(max(map(abs,integers))),
                         "old_bits":int(certificate["original_coefficient_bound"]).bit_length(),
                         "new_bits":certificate["coefficient_bound_bits"],
                         "old_required_primes":required_primes(reduction,int(certificate["original_coefficient_bound"])),
                         "new_required_primes":required_primes(reduction,int(certificate["coefficient_bound"])),
                         "proof":certificate})
    corrupted = deepcopy(certificate)
    corrupted["left_integer_basis"][0] = [0]*len(corrupted["left_integer_basis"])
    try:
        verify_certificate(reduction,corrupted)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("A noninvertible change of basis was accepted.")
    corrupted = deepcopy(certificate)
    corrupted["coefficient_bound"] = str(int(corrupted["coefficient_bound"])-1)
    try:
        verify_certificate(reduction,corrupted)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("An altered coefficient bound was accepted.")
    zero = SeriesReduction(original.G,[[Fraction(0)]*original.H for _ in original.full_sources])
    zero_certificate = coefficient_certificate(zero)
    verify_certificate(zero,zero_certificate)
    if int(zero_certificate["coefficient_bound"])!=0:
        raise ArithmeticError("The dependent-column numerator is not exactly zero.")
    return {"small_full_source_polynomials":small,"archived_full_polynomials":archived,
            "nonunimodular_basis_rejected":True,"altered_bound_rejected":True,
            "dependent_constant_columns_zero":True}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    record = checks()
    target = HERE / "height_controls.json"
    if args.write:
        target.write_text(json.dumps(record,indent=2)+"\n")
    elif record != json.loads(target.read_text()):
        raise ArithmeticError("The exact height controls changed.")
    print("Every integer basis and full coefficient dictionary agrees.",flush=True)
    for row in record["archived_full_polynomials"]:
        print(row["index"],row["old_bits"],"->",row["new_bits"],"bits;",
              row["old_required_primes"],"->",row["new_required_primes"],"primes",flush=True)

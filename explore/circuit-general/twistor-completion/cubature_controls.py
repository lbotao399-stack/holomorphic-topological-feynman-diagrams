"""Exact orbit identities and all monomial moments for the reduced interval rule."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import gzip
import json
from math import comb, prod, factorial

import numpy as np

from complete import HERE, input_cases, SeriesReduction, reconstruct, inspect
from fast_sample import VectorSampler
from interval_cubature import orbit_rule, node_count
from unimodular_height import coefficient_certificate


def check():
    symbolic = []
    for intervals in range(2,9):
        for degree in range(1,min(2*intervals,10)):
            rule = orbit_rule(intervals,degree)
            if rule is None:
                continue
            for k in range(degree//2+1):
                value = sum(weight*Fraction(comb(j,k),comb(intervals,k))
                            for j,weight in rule)
                if value != Fraction(5,9)**k:
                    raise ArithmeticError("A symbolic orbit moment differs from the original tensor rule.")
            symbolic.append({"intervals":intervals,"total_degree":degree,
                             "original_nodes":3**intervals,
                             "reduced_nodes":node_count(intervals,rule),
                             "total_orbit_weights":[[j,str(weight)] for j,weight in rule]})
    graph,sources = next((g,s) for name,i,g,s in input_cases() if name == "twistor" and i == 83)
    sampler = VectorSampler(SeriesReduction(graph,sources),threads=1)
    if sampler.tensor_node_count != 729 or sampler.node_count != 297:
        raise ArithmeticError("The historical six-interval rule has changed.")
    exponents = [powers for powers in product(range(5),repeat=6) if sum(powers)<=9]
    digest = sha256()
    for prime in (2147483647,2147483629,2147483587):
        data = sampler._data(prime)
        nodes = data[-2].reshape(297,6)
        weights = data[-1]
        powers = np.ones((6,5,297),dtype=np.int64)
        for axis in range(6):
            for exponent in range(1,5):
                powers[axis,exponent] = powers[axis,exponent-1]*nodes[:,axis]%prime
        observed = []
        for exponents_row in exponents:
            values = weights.copy()
            for axis,exponent in enumerate(exponents_row):
                values = values*powers[axis,exponent]%prime
            result = int(values.sum())%prime
            expected = pow(prod(exponent+1 for exponent in exponents_row),-1,prime)
            if result != expected:
                raise ArithmeticError("A complete original interval monomial has the wrong exact integral.")
            observed.append(result)
        digest.update(np.asarray(observed,dtype=np.int64).tobytes())
    rule = orbit_rule(6,9)
    omitted = sum(weight*Fraction(comb(j,4),comb(6,4)) for j,weight in rule if j!=6)
    if omitted == Fraction(5,9)**4:
        raise ArithmeticError("The omitted dense orbit was not detected by its fourth mixed moment.")
    geometries = []
    cases = {index:(graph,sources) for name,index,graph,sources in input_cases()
             if name == "twistor"}
    for index in (58,75,551):
        mixed = VectorSampler(SeriesReduction(*cases[index]),threads=1)
        dimensions = mixed.dimensions
        boundaries = [0]
        for dimension in dimensions:
            boundaries.append(boundaries[-1]+dimension)
        exponent_rows = [row for row in product(range(5),repeat=sum(dimensions))
                         if sum(row)<=9 and all(sum(row[a:b])<=4
                                               for a,b in zip(boundaries,boundaries[1:]))]
        fingerprint = sha256()
        for prime in (2147483647,2147483629,2147483587):
            data = mixed._data(prime)
            nodes = data[-2].reshape(mixed.node_count,sum(dimensions)).copy()
            for a,b in zip(boundaries,boundaries[1:]):
                nodes[:,a+1:b] = (nodes[:,a+1:b]-nodes[:,a:b-1])%prime
            powers = np.ones((sum(dimensions),5,mixed.node_count),dtype=np.int64)
            for axis in range(sum(dimensions)):
                for exponent in range(1,5):
                    powers[axis,exponent] = powers[axis,exponent-1]*nodes[:,axis]%prime
            results = []
            for row in exponent_rows:
                terms = data[-1].copy()
                for axis,exponent in enumerate(row):
                    terms = terms*powers[axis,exponent]%prime
                actual = int(terms.sum())%prime
                expected = Fraction(1)
                for dimension,a,b in zip(dimensions,boundaries,boundaries[1:]):
                    expected *= Fraction(prod(factorial(x) for x in row[a:b]),
                                         factorial(sum(row[a:b])+dimension))
                if actual != expected.numerator*pow(expected.denominator,-1,prime)%prime:
                    raise ArithmeticError("A complete original mixed-simplex monomial has the wrong exact integral.")
                results.append(actual)
            fingerprint.update(np.asarray(results,dtype=np.int64).tobytes())
        geometries.append({"graph":index,"dimensions":list(dimensions),
                           "original_nodes":mixed.tensor_node_count,"reduced_nodes":mixed.node_count,
                           "monomials_per_prime":len(exponent_rows),"primes":3,
                           "monomial_residues_sha256":fingerprint.hexdigest()})
    reduction = sampler.reduction
    certificate = coefficient_certificate(reduction)
    integers,primes = reconstruct(reduction,certificate,threads=1)
    original_path = HERE.parent / "twistor-wheel-periods/case_083.json"
    original = json.loads(original_path.read_text())
    original_payload = gzip.decompress(original_path.with_suffix(".txt.gz").read_bytes())
    if (certificate["denominator"] != original["cleared_denominator"]
            or integers != list(map(int,original_payload.splitlines()))):
        raise ArithmeticError("The complete reduced-cubature polynomial differs from its original archive.")
    result = inspect(83,reduction,integers,primes,certificate=certificate)
    if result["channels"] != original["channels"]:
        raise ArithmeticError("The original exact period changed under cubature reduction.")
    return {"symbolic_orbit_systems":symbolic,
            "historical_rule":{"original_nodes":729,"reduced_nodes":297,
                               "monomials_per_prime":len(exponents),"primes":3,
                               "monomial_residues_sha256":digest.hexdigest(),
                               "omitted_dense_orbit_rejected":True},
            "mixed_simplex_rules":geometries,
            "complete_original_polynomial":{"index":83,"coefficient_slots":len(integers),
                                            "integer_sha256":sha256(original_payload).hexdigest(),
                                            "channels":result["channels"],
                                            "both_independent_fibre_integrations":True,
                                            "original_density_and_scalar_controls":True}}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    record = check()
    target = HERE / "cubature_controls.json"
    if args.write:
        target.write_text(json.dumps(record,indent=2)+"\n")
    elif record != json.loads(target.read_text()):
        raise ArithmeticError("The exact reduced-cubature controls differ from their archive.")
    print("All symbolic orbit systems and complete original monomial moments pass.")
    print(json.dumps(record["historical_rule"],indent=2))

"""Independent beta-recursion and archived-polynomial denominator controls."""
from argparse import ArgumentParser
from copy import deepcopy
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from math import comb, lcm, prod

from complete import HERE, SeriesReduction, input_cases
from joint_denominator import coefficient_certificate, moment_certificate
from linear_height import coefficient_certificate as original_certificate, check_density
from unimodular_height import verify_certificate


def recursive_simplex_moment(powers):
    """Integrate the first coordinate by its beta integral, then recurse."""
    if not powers:
        return Fraction(1)
    total = sum(powers) + len(powers)
    return recursive_simplex_moment(powers[1:]) / (total * comb(total - 1, powers[0]))


def independent_moments(dimensions):
    common, count, digest = 1, 0, sha256()
    for powers in product(range(5), repeat=sum(dimensions)):
        if sum(powers) > 9:
            continue
        blocks, offset = [], 0
        for dimension in dimensions:
            blocks.append(powers[offset:offset + dimension])
            offset += dimension
        if any(sum(block) > 4 for block in blocks):
            continue
        value = prod((recursive_simplex_moment(block) for block in blocks),
                     start=Fraction(1))
        common = lcm(common, value.denominator)
        count += 1
        digest.update((repr(powers) + ':' + str(value) + '\n').encode())
    expected = moment_certificate(tuple(dimensions))
    assert common == expected['joint_moment_denominator']
    assert count == expected['complete_monomial_count']
    assert digest.hexdigest() == expected['complete_moment_sha256']
    return expected


def controls():
    moment_rows = [independent_moments(dimensions) for dimensions in
                   [(1, 1, 1, 1, 1, 1), (2, 1, 1, 1, 1),
                    (2, 2, 1, 1), (2, 2, 2)]]
    cases = {index: (graph, sources) for family, index, graph, sources in input_cases()
             if family == 'twistor'}
    polynomials = []
    for index in (56, 58, 83, 245, 437):
        reduction = SeriesReduction(*cases[index])
        certificate = coefficient_certificate(reduction)
        verify_certificate(reduction, certificate)
        old_denominator = original_certificate(reduction)['denominator']
        new_denominator = certificate['denominator']
        assert old_denominator % new_denominator == 0
        factor = old_denominator // new_denominator
        directory = 'twistor-linear-height' if index == 58 else 'twistor-wheel-periods'
        path = HERE.parent / directory / f'case_{index:03}.txt.gz'
        payload = gzip.decompress(path.read_bytes())
        values = list(map(int, payload.splitlines()))
        assert all(value % factor == 0 for value in values)
        new_values = [value // factor for value in values]
        assert max(map(abs, new_values)) <= int(certificate['coefficient_bound'])
        polynomials.append({
            'index': index, 'coefficient_slots': len(values),
            'nonzero_coefficients': sum(bool(value) for value in values),
            'original_denominator': old_denominator,
            'joint_denominator': new_denominator,
            'exact_integer_divisor': factor,
            'original_integer_sha256': sha256(payload).hexdigest(),
            'new_maximum_integer_coefficient': str(max(map(abs, new_values))),
            'new_coefficient_bound_bits': certificate['coefficient_bound_bits'],
            'original_grounded_density_controls': check_density(reduction, [
                range(1, reduction.G.ne + 1),
                [2 + edge % 7 for edge in range(reduction.G.ne)]])})
    rejected = []
    for name in ('moment_denominator', 'coefficient_bound'):
        corrupted = deepcopy(certificate)
        corrupted[name] = (str(int(corrupted[name]) - 1) if name == 'coefficient_bound'
                           else corrupted[name] - 1)
        try:
            verify_certificate(reduction, corrupted)
        except ArithmeticError:
            rejected.append(name)
        else:
            raise ArithmeticError('An altered exact denominator certificate was accepted.')
    corrupted = deepcopy(certificate)
    corrupted['joint_fraction_certificate']['complete_moment_sha256'] = '0' * 64
    try:
        verify_certificate(reduction, corrupted)
    except ArithmeticError:
        rejected.append('moment_digest')
    else:
        raise ArithmeticError('An altered complete moment digest was accepted.')
    return {'schema': 'joint_fraction_denominator_independent_controls_v1',
            'moment_domains': moment_rows,
            'complete_monomials_checked': sum(row['complete_monomial_count']
                                             for row in moment_rows),
            'full_archived_polynomials': polynomials,
            'complete_archived_coefficients_checked': sum(row['coefficient_slots']
                                                         for row in polynomials),
            'altered_certificates_rejected': rejected}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    record = controls()
    target = HERE / 'denominator_controls.json'
    if args.write:
        target.write_text(json.dumps(record, indent=2) + '\n')
    elif record != json.loads(target.read_text()):
        raise ArithmeticError('The independent denominator receipt changed.')
    print(json.dumps({key: value for key, value in record.items()
                      if key not in {'moment_domains', 'full_archived_polynomials'}}, indent=2))

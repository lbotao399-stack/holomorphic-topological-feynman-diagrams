"""Exact common simplex denominator with the complete joint degree bound.

The original five-loop twistor current determinant has total fraction degree
at most nine, and degree at most four in each series-chain simplex.  The
denominator is the least common multiple of the exact moments of every
monomial in that full bounded space, after eliminating each last barycentric
coordinate.  No interpolation samples or reconstructed coefficients choose
the denominator or the reconstruction stopping bound.
"""
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import factorial, isqrt, lcm, prod


def compositions_at_most(length, bound):
    if length == 0:
        yield ()
        return
    for first in range(bound + 1):
        for tail in compositions_at_most(length - 1, bound - first):
            yield (first,) + tail


@lru_cache(maxsize=None)
def moment_certificate(dimensions, total_degree=9, block_degree=4):
    dimensions = tuple(dimensions)
    moments = []
    for dimension in dimensions:
        block = []
        for powers in compositions_at_most(dimension, block_degree):
            value = Fraction(prod(factorial(e) for e in powers),
                             factorial(dimension + sum(powers)))
            block.append((powers, value))
        moments.append(block)
    common, count, digest = 1, 0, sha256()
    for blocks in product(*moments):
        powers = tuple(e for block, _ in blocks for e in block)
        if sum(powers) > total_degree:
            continue
        value = prod((value for _, value in blocks), start=Fraction(1))
        common = lcm(common, value.denominator)
        count += 1
        digest.update((repr(powers) + ':' + str(value) + '\n').encode())
    return {'schema': 'joint_fraction_degree_v1',
            'simplex_dimensions': list(dimensions),
            'total_fraction_degree': total_degree,
            'degree_per_simplex': block_degree,
            'complete_monomial_count': count,
            'complete_moment_sha256': digest.hexdigest(),
            'joint_moment_denominator': common}


def _scope(reduction):
    dimensions = tuple(chain.length - 1 for chain in reduction.chains
                       if chain.length > 1)
    if reduction.n != 5 or reduction.H != 3 or sum(dimensions) > 6:
        raise ValueError('This certificate is scoped to the original five-loop twistor graphs.')
    if len(reduction.chains) - 1 > 9:
        raise ValueError('The original affine determinant exceeds degree nine.')
    return dimensions


def improve(reduction, previous):
    proof = moment_certificate(_scope(reduction))
    old = previous['moment_denominator']
    new = proof['joint_moment_denominator']
    if old % new:
        raise ArithmeticError('The joint denominator does not divide the original product denominator.')
    squared = int(previous['hadamard_squared'])
    prefactor = Fraction(previous['linear_minor_prefactor'])
    numerator = squared * (new * abs(prefactor.numerator)) ** 2
    denominator = (previous['simplex_volume_denominator'] * prefactor.denominator) ** 2
    bound = isqrt(numerator // denominator)
    bound += int(bound * bound * denominator < numerator)
    changed = ('moment_denominator', 'denominator', 'coefficient_bound',
               'coefficient_bound_bits', 'crt_modulus_must_exceed')
    proof['previous_fields'] = {key: previous[key] for key in changed}
    return {**previous, 'joint_fraction_certificate': proof,
            'moment_denominator': new,
            'denominator': new * previous['source_scaling_factor'],
            'coefficient_bound': str(bound),
            'coefficient_bound_bits': bound.bit_length(),
            'crt_modulus_must_exceed': str(2 * bound)}


def coefficient_certificate(reduction):
    from unimodular_height import coefficient_certificate as previous_certificate
    return improve(reduction, previous_certificate(reduction))


def verify_certificate(reduction, certificate, previous_verifier):
    proof = certificate['joint_fraction_certificate']
    previous = {key: value for key, value in certificate.items()
                if key != 'joint_fraction_certificate'}
    previous.update(proof['previous_fields'])
    previous_verifier(reduction, previous)
    if improve(reduction, previous) != certificate:
        raise ArithmeticError('The full joint denominator or strict height certificate changed.')

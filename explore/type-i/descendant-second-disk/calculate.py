"""Exact cyclic second disk with a scalar descendant and a general polyvector.

Covector labels -2 and -1 are respectively the polyvector and scalar momenta.
Nonnegative labels are the ordered open momenta after the spectator.
The independent replay does not import this file or descendant_disk.py.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction
from functools import cache
from math import factorial
from pathlib import Path
import argparse
import hashlib
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from descendant_disk import operation as original_first_disk, expand


def clean(values):
    return {key: value for key, value in values.items() if value}


@cache
def first(k, ell):
    return {tuple(-2 if label == -1 else label for label in slots): value
            for slots, value in original_first_disk(k, ell).items()}


def substitute(symbol, arguments, coefficient_momenta=None):
    coefficient_momenta = coefficient_momenta or {}
    out = Counter()
    for slots, value in symbol.items():
        vectors = tuple(coefficient_momenta.get(label, ((label, 1),))
                        if label < 0 else arguments[label] for label in slots)
        for key, coefficient in expand(vectors).items():
            out[key] += value * coefficient
    return clean(out)


def first_bracket(k, ell, s):
    """Full ordinary Gerstenhaber bracket [scalar first disk, polyvector first disk]."""
    m, n = k + 2 * ell, 2 * s
    arguments = [((i, 1),) for i in range(m + n - 1)]
    unit = Fraction(factorial(s), factorial(n))
    out = Counter()
    for i in range(n):
        for key, value in substitute(first(k, ell), arguments[i:i + m]).items():
            out[key] += unit * value * (-1) ** ((m - 1) * i)
    for i in range(m):
        fused = ((-1, 1),) + tuple((j, 1) for j in range(i, i + n))
        collapsed = arguments[:i] + [fused] + arguments[i + n:]
        for key, value in substitute(first(k, ell), collapsed).items():
            out[key] += unit * value * (-1) ** (m + i)
    return clean(out)


def cyclic_sum(symbol, arity):
    spectator = ((-2, -1), (-1, -1)) + tuple((i, -1) for i in range(arity))
    inputs = [spectator] + [((i, 1),) for i in range(arity)]
    out = Counter()
    for rotation in range(arity + 1):
        arguments = [inputs[(1 + i + rotation) % (arity + 1)] for i in range(arity)]
        for key, value in substitute(symbol, arguments).items():
            out[key] += (-1) ** (arity * rotation) * value
    return clean(out)


def second_bcov(k, ell, s):
    """Complete signed cyclic vertex; every source and open slot is retained."""
    if s < 1 or ell < 0 or k < 0:
        raise ValueError('s >= 1, ell >= 0 and k >= 0 are required')
    m, n = k + 2 * ell, 2 * s - 1
    arity = m + n - 1
    unit = Fraction(factorial(s), factorial(2 * s))
    shifted = {tuple(label + n - 1 if label >= 0 else label for label in slots): unit * value
               for slots, value in first(k, ell).items()}
    return {key: (-1) ** k * value for key, value in cyclic_sum(shifted, arity).items()}


def product_first(k, ell, s):
    arity = k + 2 * ell + 2 * s - 2
    return substitute(first(k, ell + s - 1), [((i, 1),) for i in range(arity)],
                      {-2: ((-2, 1), (-1, 1))})


def second_ks(k, ell, s):
    out = Counter(second_bcov(k, ell, s))
    for key, value in product_first(k, ell, s).items():
        out[key] -= (-1) ** k * value
    return clean(out)


def exterior_input(symbol, momentum):
    out = Counter()
    for slots, value in symbol.items():
        for key, coefficient in expand((((momentum, 1),),) + tuple(((i, 1),) for i in slots)).items():
            out[key] += value * coefficient
    return clean(out)


def closed_bracket(k, ell, s):
    if not k:
        return {}
    arity = k + 2 * ell + 2 * s - 1
    op = substitute(first(k - 1, ell + s), [((i, 1),) for i in range(arity)],
                    {-2: ((-2, 1), (-1, 1))})
    return {key: (-1) ** k * value for key, value in exterior_input(op, -1).items()}


def hochschild(symbol, arity):
    arguments = [((i, 1),) for i in range(arity + 1)]
    out = Counter(substitute(symbol, arguments[1:]))
    for i in range(arity):
        collapsed = arguments[:i] + [arguments[i] + arguments[i + 1]] + arguments[i + 2:]
        for key, value in substitute(symbol, collapsed).items():
            out[key] += (-1) ** (i + 1) * value
    for key, value in substitute(symbol, arguments[:-1]).items():
        out[key] += (-1) ** (arity + 1) * value
    return clean(out)


def reflected(symbol, arity):
    out = Counter()
    sign = (-1) ** (arity + 1 + arity * (arity - 1) // 2)
    arguments = [((arity - i - 1, 1),) for i in range(arity)]
    for key, value in substitute(symbol, arguments).items():
        out[key] += sign * value
    return clean(out)


def encoded(symbol):
    return [[list(key), str(value)] for key, value in sorted(symbol.items())]


def case(k, ell, s):
    arity = k + 2 * ell + 2 * s - 2
    bcov, ks = second_bcov(k, ell, s), second_ks(k, ell, s)
    bracket = first_bracket(k, ell, s)
    closed = closed_bracket(k, ell, s)
    linear_bcov = exterior_input(second_bcov(k - 1, ell + 1, s), -2) if k else {}
    linear_ks = exterior_input(second_ks(k - 1, ell + 1, s), -2) if k else {}
    for representative, linear, target in ((bcov, linear_bcov, bracket),
                                            (ks, linear_ks, bracket)):
        residual = Counter(hochschild(representative, arity))
        residual.update(linear)
        residual.subtract(target)
        if representative is ks:
            residual.update(closed)
        assert not clean(residual), (k, ell, s, 'Ward', clean(residual))
        assert cyclic_sum(representative, arity) == {
            key: (arity + 1) * value for key, value in representative.items()}
        if s % 2 and (k + ell) % 2:
            assert reflected(representative, arity) == representative
    if s == 1:
        # On a divergence-free incoming tensor the old formula is recovered literally.
        actual = {key: value for key, value in ks.items() if -2 not in key}
        expected = {tuple(-1 if label == -2 else label for label in key):
                    (-1) ** k * Fraction(k + 2 * ell - 1, 2) * value
                    for key, value in first(k, ell).items() if value}
        assert actual == clean(expected)
    return {'polyvector_rank': k, 'polyvector_descendant': ell,
            'scalar_descendant': s, 'ordered_open_arguments': arity,
            'second_bcov': encoded(bcov), 'second_ks': encoded(ks),
            'first_disk_bracket': encoded(bracket), 'closed_bracket': encoded(closed),
            'linear_bcov': encoded(linear_bcov), 'linear_ks': encoded(linear_ks)}


def build():
    # Complete coefficient dictionaries, not evaluations of a few wave momenta.
    labels = [(k, ell, s) for s in (1, 3, 5) for ell in range(4) for k in range(6)
              if (k + ell) % 2]
    # Include the zero-arity scalar boundary case separately.
    labels.append((0, 0, 1))
    records = [case(*label) for label in labels]
    counts = {field: sum(len(record[field]) for record in records)
              for field in ('second_bcov', 'second_ks', 'first_disk_bracket',
                            'closed_bracket', 'linear_bcov', 'linear_ks')}
    return {'scope': 'complete scalar-descendant second-disk identities at arbitrary incoming polyvectors',
            'proof_scope': 'every s >= 1, ell >= 0 and 0 <= k <= 5',
            'physical_type_i_conditions': 's odd and k + ell odd',
            'coefficient_labels': {'-2': 'incoming polyvector momentum', '-1': 'incoming scalar momentum',
                                   'nonnegative': 'ordered open momentum after spectator'},
            'cases': records, 'counts': counts, 'case_count': len(records)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    value = build()
    target = HERE / 'coefficients.json.gz'
    raw = json.dumps(value, indent=2, sort_keys=True) + '\n'
    if args.write:
        target.write_bytes(gzip.compress(raw.encode(), mtime=0))
    else:
        assert json.loads(gzip.decompress(target.read_bytes())) == value
    print(json.dumps({'cases': value['case_count'], 'counts': value['counts'],
                      'coefficient_sha256': hashlib.sha256(raw.encode()).hexdigest(),
                      'compressed_sha256': hashlib.sha256(target.read_bytes()).hexdigest()}, sort_keys=True))

if __name__ == '__main__':
    main()

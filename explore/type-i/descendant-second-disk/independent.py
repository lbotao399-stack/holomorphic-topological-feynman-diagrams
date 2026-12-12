"""Read-only independent replay from exterior simplex forms and every action slot.

No import from calculate.py, descendant_disk.py, or the exploratory routines.
All coefficients are rational. No wave evaluation replaces a symbol identity.
"""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import factorial
from pathlib import Path
import hashlib
import gzip
import json

HERE = Path(__file__).resolve().parent


def tidy(values):
    return {key: value for key, value in values.items() if value != 0}


def append(result, values, factor=1):
    for key, value in values.items():
        result[key] += factor * value


def vector(label):
    return {label: Fraction(1)}


def exterior(vectors):
    """Iterative Grassmann multiplication; no Cartesian-product determinant expansion."""
    values = {0: Fraction(1)}
    for coefficients in vectors:
        pending = defaultdict(Fraction)
        for mask, value in values.items():
            for label, coefficient in coefficients.items():
                position = label + 2
                bit = 1 << position
                if mask & bit:
                    continue
                sign = -1 if (mask >> (position + 1)).bit_count() % 2 else 1
                pending[mask | bit] += sign * coefficient * value
        values = tidy(pending)
    out = {}
    for mask, value in values.items():
        out[tuple(position - 2 for position in range(mask.bit_length()) if mask & (1 << position))] = value
    return out


def evaluate(symbol, arguments, closed=None):
    closed = closed or {}
    result = defaultdict(Fraction)
    for slots, value in symbol.items():
        factors = [closed.get(label, vector(label)) if label < 0 else arguments[label] for label in slots]
        append(result, exterior(factors), value)
    return tidy(result)


def rotation_inputs(arity, momentum, rotation):
    spectator = defaultdict(Fraction)
    for label, coefficient in momentum.items():
        spectator[label] -= coefficient
    for label in range(arity):
        spectator[label] -= 1
    inputs = [dict(spectator)] + [vector(i) for i in range(arity)]
    return [inputs[(i + rotation) % (arity + 1)] for i in range(arity + 1)]


@cache
def simplex_numerator(k, ell):
    """Integrate omega^ell times the derivative forms on the ordered m-simplex."""
    m = k + 2 * ell
    # Exterior power of omega=sum_i dtheta_i wedge dtheta_(i+1).
    power = {(): Fraction(1)}
    for _ in range(ell):
        pending = defaultdict(Fraction)
        for slots, value in power.items():
            for i in range(m - 1):
                append(pending, exterior([vector(j) for j in (*slots, i, i + 1)]), value)
        power = tidy(pending)
    result = {}
    all_slots = set(range(m))
    for selected in combinations(range(m), k):
        remaining = tuple(sorted(all_slots.difference(selected)))
        coefficient = power.get(remaining, 0)
        if coefficient:
            wedge = exterior([vector(i) for i in (*remaining, *selected)])
            coefficient *= wedge.get(tuple(range(m)), 0)
            if coefficient:
                result[selected] = coefficient / factorial(m)
    return result


@cache
def first_disk(k, ell):
    m = k + 2 * ell
    result = defaultdict(Fraction)
    for rotation in range(m + 1):
        args = rotation_inputs(m, vector(-2), rotation)
        append(result, evaluate(simplex_numerator(k, ell), args[1:]),
               Fraction((-1) ** (m * rotation), m + 1))
    return tidy(result)


def face_differential(symbol, arity):
    inputs = [vector(i) for i in range(arity + 1)]
    out = defaultdict(Fraction)
    # Multiplication at the left and right exterior matrix-word ends.
    append(out, evaluate(symbol, inputs[1:]))
    append(out, evaluate(symbol, inputs[:-1]), (-1) ** (arity + 1))
    # Each original ordered inner face multiplies two neighboring inputs.
    for face in range(arity):
        merged = dict(inputs[face])
        for key, value in inputs[face + 1].items():
            merged[key] = merged.get(key, 0) + value
        args = inputs[:face] + [merged] + inputs[face + 2:]
        append(out, evaluate(symbol, args), (-1) ** (face + 1))
    return tidy(out)


def actual_first_disk_bracket(k, ell, s):
    m, scalar_arity = k + 2 * ell, 2 * s
    total = m + scalar_arity - 1
    inputs = [vector(i) for i in range(total)]
    scalar_coefficient = Fraction(factorial(s), factorial(scalar_arity))
    result = defaultdict(Fraction)
    for slot in range(scalar_arity):
        # Polyvector operation inserted into the actual scalar multiplication.
        append(result, evaluate(first_disk(k, ell), inputs[slot:slot + m]),
               scalar_coefficient * (-1) ** ((m - 1) * slot))
    for slot in range(m):
        # Scalar wave and every multiplied open wave enter the polyvector derivative.
        replaced = {-1: Fraction(1)}
        for i in range(slot, slot + scalar_arity):
            replaced[i] = 1
        args = inputs[:slot] + [replaced] + inputs[slot + scalar_arity:]
        append(result, evaluate(first_disk(k, ell), args),
               scalar_coefficient * (-1) ** (m + slot))
    return tidy(result)


@cache
def varying_every_slot(k, ell, s):
    """Vary all m+1 original first-action slots, then take its cyclic open derivative."""
    m, block = k + 2 * ell, 2 * s - 1
    arity = m + block - 1
    out = defaultdict(Fraction)
    original = first_disk(k, ell)
    coefficient = Fraction((-1) ** k * factorial(s), factorial(2 * s) * (m + 1))
    for rotation in range(arity + 1):
        inputs = rotation_inputs(arity, {-2: Fraction(1), -1: Fraction(1)}, rotation)
        for varied_slot in range(m + 1):
            original_slots = []
            for slot in range(m + 1):
                if slot < varied_slot:
                    original_slots.append(inputs[slot])
                elif slot == varied_slot:
                    merged = defaultdict(Fraction, {-1: Fraction(1)})
                    for j in range(varied_slot, varied_slot + block):
                        for label, value in inputs[j].items():
                            merged[label] += value
                    original_slots.append(tidy(merged))
                else:
                    original_slots.append(inputs[slot + block - 1])
            append(out, evaluate(original, original_slots[1:]),
                   coefficient * (-1) ** (arity * rotation))
    return tidy(out)


def product_disk(k, ell, s):
    arity = k + 2 * ell + 2 * s - 2
    return evaluate(first_disk(k, ell + s - 1), [vector(i) for i in range(arity)],
                    {-2: {-2: Fraction(1), -1: Fraction(1)}})


def insert_covector(symbol, label):
    out = defaultdict(Fraction)
    for slots, value in symbol.items():
        append(out, exterior([vector(label)] + [vector(i) for i in slots]), value)
    return tidy(out)


def closed_schouten(k, ell, s):
    if not k:
        return {}
    arity = k + 2 * ell + 2 * s - 1
    operation = evaluate(first_disk(k - 1, ell + s), [vector(i) for i in range(arity)],
                         {-2: {-2: Fraction(1), -1: Fraction(1)}})
    return {key: (-1) ** k * value for key, value in insert_covector(operation, -1).items()}


def read_symbol(record, field):
    return {tuple(key): Fraction(value) for key, value in record[field]}


@cache
def ks_vertex(k, ell, s):
    result = defaultdict(Fraction, varying_every_slot(k, ell, s))
    append(result, product_disk(k, ell, s), -(-1) ** k)
    return tidy(result)


@cache
def linear_vertex(k, ell, s, mode):
    if not k:
        return {}
    calculated = varying_every_slot(k - 1, ell + 1, s) if mode == 'bcov' else ks_vertex(k - 1, ell + 1, s)
    return insert_covector(calculated, -2)


def rotation_residual(symbol, arity):
    rotated = rotation_inputs(arity, {-2: Fraction(1), -1: Fraction(1)}, 1)
    out = defaultdict(Fraction, symbol)
    append(out, evaluate(symbol, rotated[1:]), -(-1) ** arity)
    return tidy(out)


def reversal_residual(symbol, arity):
    sign = (-1) ** (arity + 1 + arity * (arity - 1) // 2)
    out = defaultdict(Fraction, symbol)
    append(out, evaluate(symbol, [vector(arity - 1 - i) for i in range(arity)]), -sign)
    return tidy(out)


def main():
    raw = gzip.decompress((HERE / 'coefficients.json.gz').read_bytes())
    archive = json.loads(raw)
    identities = 0
    checked = 0
    negative = {'omitted_incoming_divergence': 0,
                'omitted_coordinate_change': 0,
                'changed_coefficient': 0,
                'wrong_cyclic_sign': 0}
    boundary_values = []
    for record in archive['cases']:
        k = record['polyvector_rank']
        ell = record['polyvector_descendant']
        s = record['scalar_descendant']
        arity = record['ordered_open_arguments']
        bcov = varying_every_slot(k, ell, s)
        ks = ks_vertex(k, ell, s)
        bracket = actual_first_disk_bracket(k, ell, s)
        schouten = closed_schouten(k, ell, s)
        linear_bcov = linear_vertex(k, ell, s, 'bcov')
        linear_ks = linear_vertex(k, ell, s, 'ks')
        values = {'second_bcov': bcov, 'second_ks': ks, 'first_disk_bracket': bracket,
                  'closed_bracket': schouten, 'linear_bcov': linear_bcov, 'linear_ks': linear_ks}
        for field, actual in values.items():
            assert actual == read_symbol(record, field), (k, ell, s, field)
            checked += len(actual)
        for mode in ('bcov', 'ks'):
            second = values['second_' + mode]
            residual = defaultdict(Fraction, face_differential(second, arity))
            append(residual, values['linear_' + mode])
            append(residual, bracket, -1)
            if mode == 'ks':
                append(residual, schouten)
            assert not tidy(residual), (k, ell, s, mode, 'Ward')
            assert not rotation_residual(second, arity), (k, ell, s, mode, 'cyclic')
            identities += 2
            if s % 2 and (k + ell) % 2:
                assert not reversal_residual(second, arity), (k, ell, s, mode, 'reversal')
                identities += 1
        if linear_bcov:
            bad = defaultdict(Fraction, face_differential(bcov, arity))
            append(bad, bracket, -1)
            assert tidy(bad)
            negative['omitted_incoming_divergence'] += 1
        if schouten:
            # Treating the BCOV vertex as the KS vertex leaves the original closed bracket.
            bad = defaultdict(Fraction, face_differential(bcov, arity))
            append(bad, linear_bcov)
            append(bad, bracket, -1)
            append(bad, schouten)
            assert tidy(bad)
            negative['omitted_coordinate_change'] += 1
        if bcov:
            # A changed original coefficient must fail the full Ward identity.
            for changed in bcov:
                delta = {changed: Fraction(1, 97)}
                if face_differential(delta, arity):
                    altered = dict(bcov)
                    altered[changed] += Fraction(1, 97)
                    bad = defaultdict(Fraction, face_differential(altered, arity))
                    append(bad, linear_bcov)
                    append(bad, bracket, -1)
                    assert tidy(bad)
                    negative['changed_coefficient'] += 1
                    break
            if arity % 2:
                wrong = defaultdict(Fraction, bcov)
                args = rotation_inputs(arity, {-2: Fraction(1), -1: Fraction(1)}, 1)
                append(wrong, evaluate(bcov, args[1:]), -1)
                assert tidy(wrong)
                negative['wrong_cyclic_sign'] += 1
        if not k and not ell:
            assert bcov == {(): Fraction(1, 2)} and ks == {(): Fraction(-1, 2)}
            boundary_values.append(['1/2', '-1/2'])
    assert archive['case_count'] == 37
    assert all(negative.values())
    result = {'case_count': archive['case_count'], 'complete_coefficients_compared': checked,
              'whole_symbol_identities': identities, 'negative_controls': negative,
              'zero_arity_bcov_ks': boundary_values,
              'coefficient_sha256': hashlib.sha256(raw).hexdigest(),
              'proof_scope': 'all scalar descendants; all incoming polyvectors and their linear divergence',
              'replay_scope': 'all ordered coefficients of the 37 archived cases',
              'independent_imports': 'Python standard library only'}
    receipt = HERE / 'independent.json'
    encoded = json.dumps(result, sort_keys=True, indent=2) + '\n'
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(encoded, end='')

if __name__ == '__main__':
    main()

"""Exact replay of the bounded level-36 second-column archives.

The two-flavour indices on a field move with the full exterior sign.  For
each stored representative test its actual endpoint image.  For every moved
block test the full physical target again from the archived first column.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
import hashlib
import json
from math import prod
from pathlib import Path

import factor_first
import original_words as ow
from descent import classical
from polarized import add

HERE = Path(__file__).resolve().parent
FIELDS = (0, 1, 2, 5, 6, 7, 14)
ACTIONS = dict(factor_first.flavour_maps(FIELDS))
IDENTITY = (1, 2, 3)
THREE = (IDENTITY, (2, 1, 3), (3, 1, 2))
MOVES = {0: THREE, 1: THREE, 2: THREE, 3: (IDENTITY,),
         5: (IDENTITY, (2, 1, 3)), 10: (IDENTITY, (1, 3, 2)), 24: (IDENTITY,)}


def read(path):
    with gzip.open(path, 'rt') as stream:
        return json.load(stream)


def inventory():
    data = json.loads((HERE / 'next-classical-checks.json').read_text())
    return {tuple(k): (i, count) for i, (k, count) in enumerate(data['block_term_counts'])}


def source(targets):
    """Differentiate every possible contributing term before collecting."""
    @cache
    def possible(letters):
        for j, letter in enumerate(letters):
            rest = letters[:j] + letters[j+1:]
            for _, pair in ow.ALG.Q[letter]:
                if tuple(sorted(rest + pair)) in targets:
                    return True
        return False

    # The archive is -C1, so the sign here gives -Q C1.
    rows = read(HERE / 'first-endpoint-polarized.json.gz')['primitive']
    precursor = factor_first.unpack(row for row in rows if possible(tuple(sorted(row[0]))))
    result = {key: {} for key in targets}
    for diagram, c in classical(precursor).items():
        key = tuple(sorted(diagram[0]))
        if key in result:
            sign, words = ow.diagram_words(diagram)
            if sign:
                add(result[key], words, sign * c)
    return result, len(precursor)


def moved(poly, action):
    table = ACTIONS[action]
    result = {}
    for words, c in poly.items():
        sign, (letters, perm, marks) = ow.words_diagram(words)
        relabelled = tuple(table[a][0] for a in letters)
        factor, key = ow.diagram_words((relabelled, perm, marks))
        assert factor and key not in result
        result[key] = c * sign * factor * prod(table[a][1] for a in letters)
    return result


def literal_trace_zero(words):
    return any(len(w) == 1 and w[0] in FIELDS for w in words)


def verify(path):
    record = read(path)
    slots = inventory()
    original = next(key for key, (i, _) in slots.items() if i == record['block'])
    actions = MOVES[record['block']]
    targets = {tuple(sorted(ACTIONS[pi][a][0] for a in original)): pi for pi in actions}
    assert len(targets) == len(actions)
    rhs, precursors = source(targets)
    column = {}
    degrees = Counter()
    for words, value in record['second_column']:
        key = tuple(map(tuple, words))
        flat = sum(key, ())
        assert tuple(sorted(a for a in flat if a in FIELDS)) == original
        assert flat.count(101) == 2 and flat.count(100) <= 2
        assert len(flat) == 13 + flat.count(100)
        assert key not in column and Fraction(value) and not literal_trace_zero(key)
        column[key] = Fraction(value)
        degrees[flat.count(100)] += 1
    assert set(degrees) == {0, 1, 2}
    # Endpoint before literal trace simplification. No nonempty mesons are discarded.
    raw = ow.endpoint(column)
    image = {k: v for k, v in raw.items() if not literal_trace_zero(k)}
    rows = []
    for letters, pi in targets.items():
        block, count = slots[letters]
        assert moved(image, pi) == rhs[letters] and len(rhs[letters]) == count
        rows.append(dict(block=block, action=pi, terms=len(column), endpoint_terms=count))
    return dict(file=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                representative=record['block'], alternating_terms=len(record['alternating']),
                precursor_terms=precursors, by_inverse_degree=dict(sorted(degrees.items())),
                raw_endpoint_terms=len(raw), orbit=rows)


if __name__ == '__main__':
    receipts = [verify(path) for path in sorted(HERE.glob('second-column-*.json.gz'))]
    blocks = [row['block'] for receipt in receipts for row in receipt['orbit']]
    assert receipts and {r['representative'] for r in receipts}.issubset(MOVES)
    assert len(set(blocks)) == len(blocks)
    report = dict(blocks_checked=sorted(blocks), total_blocks=len(inventory()),
                  rank=2, auxiliary_flavours=3, complete_lift=False, receipts=receipts)
    encoded = json.dumps(report, indent=2)
    assert json.loads(encoded) == json.loads((HERE / 'second-column-checks.json').read_text())
    print(encoded)

"""Read any summand of the level-36 affine, original-operator expansion.

Example: python coherent_archive.py --record 127
Use --permutation 1,0,2,... to request a right permutation of the row
targets, indexed from zero. The default is the identity at that length.
"""
from bisect import bisect_right
from fractions import Fraction
from functools import cached_property
import gzip
from itertools import permutations
import json
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
RECORD = struct.Struct('<Bh')


def cycle_key(p, marks):
    """Encode the simultaneous conjugacy class of a permutation and its marks."""
    n = len(marks)
    if len(p) != n or sorted(p) != list(range(n)):
        raise ValueError('a permutation of all physical slots is required')
    remaining = set(range(n))
    pieces = []
    while remaining:
        i = min(remaining)
        bits = []
        while i in remaining:
            remaining.remove(i)
            bits.append(int(marks[i] == 'h'))
            i = p[i]
        pieces.append((len(bits), min(bits[i:]+bits[:i] for i in range(len(bits)))))
    code = 0
    for length, bits in sorted(pieces):
        for i, bit in enumerate(bits):
            code = code*4 + 2*bit + (i+1 == length)
    return code


class Archive:
    def __init__(self):
        with gzip.open(HERE / 'coherent-index.gz', 'rt') as stream:
            self.index = json.load(stream)
        with gzip.open(HERE / 'coherent-coefficients.gz', 'rb') as stream:
            self.raw = stream.read()
        self.offsets = [r['offset'] for r in self.index['terms']]

    def __len__(self):
        return len(self.raw) // RECORD.size

    @cached_property
    def table(self):
        tables = []
        with gzip.open(HERE / 'coloured-inverse.txt.gz', 'rt') as stream:
            for j in range(10):
                y, h, denominator, count = map(int, next(stream).split())
                assert (y, h) == (9, j)
                values = dict(tuple(map(int, next(stream).split())) for _ in range(count))
                assert len(values) == count
                tables.append((values, denominator))
            assert not stream.read()
        return tables

    def decode(self, index):
        if index < 0 or index >= len(self):
            raise IndexError(index)
        source = self.index['terms'][bisect_right(self.offsets, index)-1]
        rank = index-source['offset']
        groups = [self.index['groups'][i]['records'] for i in source['groups']]
        selected = []
        for group in reversed(groups):
            rank, offset = divmod(rank, len(group))
            selected.append(group[offset][0])
        assert rank == 0
        letters, pairing, marks = [], [], []
        for block in reversed(selected):
            for word in block:
                start = len(letters)
                letters.extend(word[::2])
                marks.extend('h' if t == 101 else 'y' for t in word[1::2])
                pairing.extend((*range(start+1, len(letters)), start))
        h, scaled = RECORD.unpack_from(self.raw, RECORD.size*index)
        assert marks.count('h') == h and marks.count('y') == 9
        return tuple(letters), tuple(pairing), ''.join(marks), scaled

    def entry(self, index, right=None):
        """Return the original decorated diagram and its unnormalized coefficient."""
        letters, base, marks, scaled = self.decode(index)
        h = marks.count('h')
        if right is None:
            right = tuple(range(len(letters)))
        values, denominator = self.table[h]
        numerator = values[cycle_key(right, marks)]
        return (letters, tuple(base[i] for i in right), marks), Fraction(scaled*numerator, 3*denominator)

    def terms(self, index):
        """Stream the complete ordered sum at this record, including repeated words."""
        n = 9 + self.raw[RECORD.size*index]
        for right in permutations(range(n)):
            yield self.entry(index, right)


    @cached_property
    def corrections(self):
        with gzip.open(HERE / 'pure-seed-correction.gz', 'rt') as stream:
            return json.load(stream)

    @cached_property
    def prefix(self):
        table = {}
        with (HERE / 'prefix-inverse.txt').open() as stream:
            for header in stream:
                y, h, denominator, count = map(int, header.split())
                values = dict(tuple(map(int, next(stream).split())) for _ in range(count))
                assert len(values) == count
                table[y, h] = values, denominator
        return table

    def seed(self, index):
        """The literal 633-term source. No inverse factors in this column."""
        source = self.index['terms'][index]
        letters, pairing = [], []
        for i in source['groups']:
            group = self.index['groups'][i]
            for _ in range(group['copies']):
                start = len(letters)
                letters.extend(group['word'])
                pairing.extend((*range(start+1, len(letters)), start))
        return (tuple(letters), tuple(pairing), 'x'*9), Fraction(-source['seed_weight'], 3)

    def correction(self, index, right=None):
        """The QB correction. Permute only the active rows, in their current order."""
        letters, base, marks, scaled = self.corrections[index]
        active = [i for i, t in enumerate(marks) if t != 'x']
        short = ''.join(marks[i] for i in active)
        if right is None:
            right = tuple(range(len(active)))
        values, denominator = self.prefix[short.count('y'), 1]
        numerator = values[cycle_key(right, short)]
        wiring = list(base)
        for i, r in enumerate(right):
            wiring[active[i]] = base[active[r]]
        return (tuple(letters), tuple(wiring), marks), Fraction(scaled*numerator, 3*denominator)

    def column(self, degree):
        """Stream the full corrected sum. The larger columns have enormous length."""
        if not 0 <= degree <= 9:
            raise ValueError('column must be between 0 and 9')
        if not degree:
            for i in range(len(self.index['terms'])):
                yield self.seed(i)
            return
        for i in range(len(self)):
            if self.raw[RECORD.size*i] == degree:
                yield from self.terms(i)
        if degree == 1:
            for i, (_, _, marks, _) in enumerate(self.corrections):
                for right in permutations(range(1+marks.count('y'))):
                    yield self.correction(i, right)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=['main', 'seed', 'correction'], default='main')
    parser.add_argument('--record', type=int, required=True)
    parser.add_argument('--permutation', type=lambda s: tuple(map(int, s.split(','))))
    args = parser.parse_args()
    archive = Archive()
    if args.part == 'seed':
        if args.permutation is not None:
            parser.error('the pure seed has no active rows')
        result = archive.seed(args.record)
    elif args.part == 'correction':
        result = archive.correction(args.record, args.permutation)
    else:
        result = archive.entry(args.record, args.permutation)
    (letters, perm, marks), coefficient = result
    print(json.dumps(dict(letters=letters, pairing=perm, marks=marks,
                          coefficient=str(coefficient))))

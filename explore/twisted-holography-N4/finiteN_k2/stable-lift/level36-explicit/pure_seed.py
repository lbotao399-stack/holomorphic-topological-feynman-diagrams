"""Transport the coherent solution back to the exact affine pure-x seed."""
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from math import factorial

from coherent_archive import Archive, HERE, cycle_key
import factor_first
from primary import ALG, centered_level_36
from descent import classical, trace_chain, collect
from polarized import add, swapped


def prefix_table():
    tables = {}
    with (HERE/'prefix-inverse.txt').open() as stream:
        for header in stream:
            y, h, denominator, number = map(int, header.split())
            values = {k: Fraction(v, denominator) for k, v in
                      (map(int, next(stream).split()) for _ in range(number))}
            assert len(values) == number
            tables[y, h] = values
    return tables


def decode(code, n):
    p, marks = [], []
    for i in reversed(range(n)):
        marks.append('h' if (code >> (2*i+1)) & 1 else 'y')
        if code >> (2*i) & 1:
            start = len(p)
            p.extend((*range(start+1, n-i), start))
    assert cycle_key(p, marks) == code
    return tuple(p), ''.join(marks)


def verify_table(tables):
    # All placements of the unique h are covered up to simultaneous relabelling.
    total = 0
    for y in range(9):
        layer = tables[y, 1]
        for code, value in layer.items():
            p, m = decode(code, y+1)
            assert m.count('h') == 1
            i = m.index('h')
            switched = sum(layer[cycle_key(swapped(p, i, j), m)] for j in range(y+1) if j != i)
            x = Fraction(0)
            if p[i] == i:
                short = tuple(v-(v>i) for r, v in enumerate(p) if r != i)
                x = tables[y, 0][cycle_key(short, 'y'*y)]
            assert 18*value - switched == x
            assert 2*value + switched == tables[y+1, 0][cycle_key(p, 'y'*(y+1))]
            total += 1
    assert tables[0, 0] == {0: 1}
    values, denominator = Archive().table[0]
    assert tables[9, 0] == {k: Fraction(v, denominator) for k, v in values.items()}
    return total


def differentiate(diagram):
    letters, pairing, marks = diagram
    parity = marks.count('h') % 2
    for i, letter in enumerate(letters):
        if ALG.Q[letter]:
            perm = tuple(v + (v > i) for v in pairing)
            new_perm = perm[:i] + (i+1,) + perm[i:]
            tags = marks[:i] + 'x' + marks[i:]
            for sign, pair in ALG.Q[letter]:
                yield (letters[:i] + pair + letters[i+1:], new_perm, tags), (-1)**parity*sign
        parity ^= ALG.par[letter]


def normalized_endpoint(diagram):
    letters, pairing, marks = diagram
    assert marks.count('h') == 1
    for tag in 'xy':
        yield letters, pairing, marks.replace('h', tag)


def build(write=False):
    table_checks = verify_table(prefix_table())
    initial = trace_chain(centered_level_36())
    assert len(initial) == 633
    archive = {}
    moves = 0
    homotopy = {}
    full_endpoint = {}
    for (letters, pairing, x), value in sorted(initial.items()):
        assert x == 'x'*9
        difference = {}
        for i in range(9):
            row = (letters, pairing, 'y'*i+'h'+'x'*(8-i))
            a = int(3*value)*(-1)**i
            assert a == 3*value*(-1)**i
            add(homotopy, row, a)
            for target in normalized_endpoint(row):
                add(difference, target, a)
            for output, sign in differentiate(row):
                add(archive, output, a*sign)
                moves += 1
        assert difference == {(letters, pairing, x): 3*value,
                              (letters, pairing, 'y'*9): 3*value}
    # Independent full endpoint and next-classical replay on the archived records.
    encoded = json.dumps([[l, p, m, a] for (l, p, m), a in sorted(archive.items())],
                         separators=(',', ':')).encode()
    path = HERE/'pure-seed-correction.gz'
    if write:
        with gzip.GzipFile(filename=str(path), mode='wb', compresslevel=6, mtime=0) as stream:
            stream.write(encoded)
    with gzip.open(path, 'rb') as stream:
        assert stream.read() == encoded
    square = {}
    for diagram, value in archive.items():
        for output in normalized_endpoint(diagram):
            add(full_endpoint, output, value)
        for output, sign in differentiate(diagram):
            add(square, output, value*sign)
    assert not square
    # Add Delta of the coherent C1, which equals -Q of its all-minus-y C0.
    for (letters, pairing, _), value in initial.items():
        for output, sign in differentiate((letters, pairing, 'y'*9)):
            add(full_endpoint, output, sign*int(3*value))
    canonical = {}
    for (letters, p, marks), value in full_endpoint.items():
        assert set(marks) == {'x'}
        collect(canonical, letters, p, marks, Fraction(value, 3))
    expected = classical(initial)
    assert len(expected) == 7222 and canonical == {k: -v for k, v in expected.items()}
    decoded = Archive()
    assert dict(decoded.column(0)) == initial
    assert len(decoded.corrections) == len(archive)
    correction_size = 0
    for i, (diagram, value) in enumerate(sorted(archive.items())):
        original, coefficient = decoded.correction(i)
        assert diagram == original and value*coefficient > 0
        correction_size += factorial(diagram[2].count('y')+1)
    main_size = sum(factorial(9+j) for j in decoded.raw[::3] if j)
    assert correction_size == 5365926108
    assert main_size + correction_size + len(initial) == 3524041247232241753941
    return dict(pure_seed_terms=len(initial), prefix_homotopy_terms=len(homotopy),
                uncollected_correction=correction_size,
                uncollected_corrected_total=main_size+correction_size+len(initial),
                prefix_table_identities=table_checks, raw_correction_terms=moves,
                stored_correction_terms=len(archive), corrected_endpoint_terms=len(canonical),
                second_column_change=len(square), sha256=sha256(path.read_bytes()).hexdigest(),
                prefix_table_sha256=sha256((HERE/'prefix-inverse.txt').read_bytes()).hexdigest())


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    print(json.dumps(build(parser.parse_args().write), indent=2))

"""Original 16 by 3 current tensor and the arbitrary dipole tower at 195."""
import json
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from direct import (ROWS, ChainCurrentPeriods, CurrentRelations, SparseEngine,
                    certify, digest, encoded, finish, scalar)
from path_bare import SKEL, TARGETS, UNIT, paired_unit, save

HERE = Path(__file__).resolve().parent


def convert(row):
    return {k: Q(v) for k, v in row.items()}


def integrate(index, export):
    row = ROWS[index]
    ref, = (r for r in json.loads((HERE/'path_bare.json').read_text())['rows']
            if r['index'] == index)
    route = ref['route'].copy()
    assert route['core'] == UNIT
    route['edges'] = tuple(map(tuple, route['edges']))
    TARGETS[UNIT] = (UNIT, True, SKEL[UNIT])
    obj = SparseEngine(row, tree=tuple(ref['tree']))
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    records = []
    for n in (0, 1):
        poly = chain.numerator(15, 0) if n else chain.base
        rec, steps = scalar(obj, route, poly, 8 + n)
        rec['terms'].sort()
        info = dict(power=n, level=8+n, series_terms=len(poly), steps=steps,
                    scalar_terms=len(rec['terms']), denominator=rec['denominator'],
                    scalar_sha256=digest(rec))
        if not n:
            assert info['scalar_sha256'] == ref['scalar_sha256']
        plane = list(paired_unit(rec))
        finish(plane, 66, info)
        assert info['diagonal_terms'] == 0
        if not n:
            assert info['channels'] == ref['channels']
        if export:
            save(export/f'195.{n}.scalar.json', rec)
            save(export/f'195.{n}.plane.json', plane)
        records.append(info)
    return records


def linear(a, x, b, y):
    t = {k: a*x.get(k, 0) + b*y.get(k, 0) for k in x.keys() | y.keys()}
    return {k: v for k, v in t.items() if v}


def tensor(m, records):
    """Inputs are a nonnegative integer and the two angular integrations."""
    assert type(m) is int and m >= 0
    row = ROWS[195]
    assert row['S0'] == [8, 9, 10, 11] and row['edges'][15] == [9, 10]
    rel = CurrentRelations(row)
    assert rel.free == [46, 47]
    assert all({a['vertex_permutation'][v] for v in (9, 10)} == {9, 10}
               for a in rel.automorphisms)
    bare, first = (convert(rec['channels']) for rec in records)
    k = Q(comb(m+2, 2), comb(m+7, 7))
    s = Q(comb(m+3, 3), comb(m+8, 8))
    d = k * Q(m+3, m+8)
    values = rel.reconstruct(linear(k, bare, 0, {}),
                             {46: linear(s/2, first, d/2, bare),
                              47: linear(s/2, first, -d/2, bare)})
    assert values[15][0] == linear(s, first, 0, {})
    assert linear(1, values[15][1], -1, values[15][2]) == linear(d, bare, 0, {})
    return [[encoded(v) for v in r] for r in values]


def solve(export):
    rel = CurrentRelations(ROWS[195])
    records = integrate(195, export)
    values = tensor(0, records)
    return dict(index=195, integrations=records, rank=rel.rank,
                equations=len(rel.rows), automorphisms=len(rel.automorphisms),
                first_current_coefficients=values,
                first_checks=certify([convert(v) for row in values for v in row]),
                moment_sha256={str(m): digest(tensor(m, records))
                               for m in (1, 2, 3, 4, 5, 16, 32, 97)})


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path)
    print(json.dumps(solve(parser.parse_args().export), indent=2))

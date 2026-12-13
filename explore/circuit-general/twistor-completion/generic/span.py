"""Exact rational combinations isolating the periods and the two-edge identities."""
from fractions import Fraction
from itertools import permutations
import json
from math import prod

from check_witnesses import HERE, RAW, check, require


def determinant(rows):
    n = len(rows)
    return sum((-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
               * prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def invert(records, indices):
    n = len(indices)
    weights = (0, 3, 5, 7)[:n]
    matrix = []
    for i in indices:
        channels = records[i]['channels']
        require(set(map(int, channels)) <= set(weights), 'Unexpected period')
        matrix.append([Fraction(channels.get(str(w), 0)) for w in weights])
    det = determinant(matrix)
    require(det, 'Singular evaluation')
    inverse = [[(-1)**(i+j)*determinant([row[:i]+row[i+1:]
                for row in matrix[:j]+matrix[j+1:]])/det for j in range(n)] for i in range(n)]
    for first, second in ((matrix, inverse), (inverse, matrix)):
        for i in range(n):
            for j in range(n):
                require(sum(first[i][k]*second[k][j] for k in range(n)) == int(i == j),
                        'Inverse mismatch')
    return dict(indices=indices, weights=weights, determinant=str(det),
                inverse=[list(map(str, row)) for row in inverse],
                max_nonzero_exceptions=4*n)


def run():
    families = ('SP', 'K4', 'W4', 'W5')
    check(families)
    previous = {r['index']: r for r in map(json.loads, (
        RAW/'source_rank/density_certificates.jsonl').read_text().splitlines())
        if r['family'] == 'twistor' and r['density_status'] == 'zero'}
    records = {r['index']: r for family in families
               for r in map(json.loads, (HERE/f'{family}.jsonl').read_text().splitlines())}
    pairs = {}
    for i, record in sorted(records.items()):
        original = previous[i]
        v = next(j for j, x in enumerate(original['sources'])
                 if j != record['changed_vertex'] and all(x))
        incident = [[j, 1 if a == v else -1] for j, (a, b) in enumerate(original['edges'])
                    if v in (a, b)]
        require(len(incident) == 2 and original['sources'][v] == record['full_sources'][v],
                'The source must be constant on the line')
        pairs[i] = dict(vertex=v, source=original['sources'][v], edges_and_signs=incident)
    return dict(matrices=[invert(records, indices) for indices in (
                    [55], [321, 334], [286, 298, 322], [286, 298, 322, 553])],
                pairs=pairs)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))

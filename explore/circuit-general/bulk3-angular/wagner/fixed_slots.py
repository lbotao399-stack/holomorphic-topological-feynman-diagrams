"""Constant source readings on the same six edge slots for four five-loop families."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import csv
import json

from flint import fmpq as Q, fmpq_mat as Matrix


HERE = Path(__file__).resolve().parent
SLOTS = (8, 10, 12, 13, 14, 15)
COLUMNS = ('1', 'z3', 'z5', 'z3*z3', 'z7')
GROUPS = ((97, 98, 100, 102, 109), (206, 208, 209, 211, 212),
          (279, 280, 283, 285, 287), (320, 325, 326, 327, 328))
DATA = json.loads((HERE/'../../fiveloop/enum_d3.json').read_text())['bulk3']


def cuts(edges, slots):
    """Components through the four sources as bit sets."""
    components = [1 << i for i in range(12)]
    for j, (u, v) in enumerate(edges):
        if j in slots or components[u] == components[v]:
            continue
        cell = components[u] | components[v]
        for k in range(12):
            if cell >> k & 1:
                components[k] = cell
    return components[8:]


def flux(i):
    edges = DATA[i]['edges']
    cells = cuts(edges, SLOTS)
    assert len(set(cells)) == 4
    result = []
    for s, cell in enumerate(cells, 8):
        assert cell >> 8 == (1 << (s-8))
        weights = [((cell >> u) & 1) - ((cell >> v) & 1) for u, v in edges]
        assert all(not v or j in SLOTS for j, v in enumerate(weights))
        result.append([weights[j] for j in SLOTS])
    return result


def test_lower_bound():
    last = [[g['edges'] for g in DATA if g['core'] == key] for key in ('V8_4', 'V8_3')]
    assert list(map(len, last)) == [93, 38]
    counts = Counter()
    surviving = []
    for slots in combinations(range(16), 5):
        n = sum(len(set(cuts(e, slots))) == 4 for e in last[0])
        counts[n] += 1
        if n >= 5:
            m = sum(len(set(cuts(e, slots))) == 4 for e in last[1])
            assert m < 5
            surviving.append(dict(slots=slots, V8_4=n, V8_3=m))
    assert len(surviving) == 12 and sum(counts.values()) == 4368
    return dict(histogram=counts, survivors=surviving)


def main():
    rows = {}
    for name in ('path_bare.csv', 'more_bare.csv'):
        with (HERE.parent/name).open() as f:
            for row in csv.DictReader(f):
                rows[int(row['index'])] = row
    for i in GROUPS[-1]:
        a = json.loads((HERE/f'{i}.json').read_text())
        assert a['index'] == i and set(a['channels']) <= set(COLUMNS)
        rows[i] = a['channels']
    result = {}
    for j, group in enumerate(GROUPS, 1):
        core = f'V8_{j}'
        assert all(DATA[i]['index'] == i and DATA[i]['core'] == core for i in group)
        matrix = Matrix([[Q(rows[i].get(k, '0')) for k in COLUMNS] for i in group])
        assert matrix.det() != 0
        inverse = matrix.inv()
        assert inverse * matrix == Matrix([[int(i==j) for i in group] for j in group])
        result[core] = dict(indices=group, flux={i:flux(i) for i in group},
                            determinant=str(matrix.det()),
                            inverse=[[str(x) for x in r] for r in inverse.tolist()])
    print(json.dumps(dict(slots=SLOTS, columns=COLUMNS, families=result,
                          obstruction=test_lower_bound()), sort_keys=True, indent=1))


if __name__ == '__main__':
    main()

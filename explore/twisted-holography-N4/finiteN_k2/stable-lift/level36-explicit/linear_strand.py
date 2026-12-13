"""Check the three lowest positive endpoint modules and their linear maps."""
from fractions import Fraction
from itertools import combinations, permutations
import json

from second_obstruction import local_checks, raising, rank
from polarized import add, delta, extend


def eliminate(row, basis, record=None):
    row = dict(row)
    while row:
        pivot = max(row)
        if pivot not in basis:
            break
        other, witness = basis[pivot]
        coefficient = row[pivot]
        extend(row, other, -coefficient)
        if record is not None:
            extend(record, witness, -coefficient)
    return row


def insert(row, basis, record=None):
    row = eliminate(row, basis, record)
    if not row:
        return False
    pivot = max(row)
    scale = Fraction(1, row[pivot])
    basis[pivot] = ({k: v*scale for k, v in row.items()},
                    {k: v*scale for k, v in record.items()} if record else None)
    return True


def module(n):
    """Return representatives for cycles modulo incoming boundaries at two y."""
    incoming, outgoing = {}, {}
    for row in raising(n, n-1):
        insert(row, incoming)
    representatives = []
    for perm in permutations(range(n)):
        for pair in combinations(range(n), 2):
            marks = ''.join('y' if i in pair else 'h' for i in range(n))
            record = {(perm, marks): Fraction(1)}
            image = delta(record, 3, 2)
            row = {k: c for k, c in image.items() if 'x' not in k[1]}
            if not insert(row, outgoing, record) and insert(record, incoming):
                assert all('x' in tags for p, tags in delta(record, 3, 2))
                representatives.append(record)
    return representatives, len(outgoing)


def linear_map(rep, incoming, flavours=3):
    image = {}
    for (perm, tags), c in delta(rep, flavours, 2).items():
        assert tags.count('x') == 1
        i = tags.index('x')
        j = perm[i]
        short = tuple(v - (v > j) for a, v in enumerate(perm) if a != i)
        marks = tags[:i] + tags[i+1:]
        add(image.setdefault((i, j), {}), (short, marks), c)
    out = {}
    for edge, row in image.items():
        # Quotient by incoming y-raising boundaries at this fixed x edge.
        assert all('x' in m for p, m in delta(row, 3, 2))
        while row:
            row = eliminate(row, incoming)
            if row:
                pivot = max(row)
                out[edge, pivot] = row.pop(pivot)
    return out


def run():
    checks = local_checks()
    rows = []
    for n, expected in ((4, 6), (5, 28)):
        incoming = {}
        for r in raising(n-1, n-2):
            insert(r, incoming)
        reps, outgoing = module(n)
        linear_rank = rank([linear_map(rep, incoming) for rep in reps])
        lower_ranks = [rank(raising(n, h)) for h in (n, n-1)]
        assert len(reps) == linear_rank == expected
        rows.append(dict(paths=n, top_three_raising_ranks=lower_ranks + [outgoing],
                         classes=len(reps), linear_rank=linear_rank))
    return dict(local=checks, maps=rows)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))

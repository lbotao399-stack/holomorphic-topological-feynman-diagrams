"""Relative planar chains in the two coefficient modules for the weight-15 test."""
from collections import defaultdict
from itertools import combinations
from math import gcd
import json


def chains(weight):
    jets = [(k-a, a) for k in range(3, weight+3) for a in range(k+1)]

    def visit(start, budget, word):
        if not budget:
            yield word
        for i in range(start, len(jets)):
            u = sum(jets[i])-2
            if u > budget:
                return
            yield from visit(i+1, budget-u, word+(jets[i],))

    yield from visit(0, weight, ())


def bracket_boundary(word):
    row = defaultdict(int)
    for i, j in combinations(range(len(word)), 2):
        (a, b), (c, d) = word[i], word[j]
        k = a*d-b*c
        if not k:
            continue
        rest = word[:i]+word[i+1:j]+word[j+1:]
        t = a+c-1, b+d-1
        if t in rest:
            continue
        rev = sum(s < t for s in rest)
        row[tuple(sorted(rest+(t,)))] += (-1)**(i+j+rev)*k
    return {k:v for k, v in row.items() if v}


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            h = min(row)
            if h not in basis:
                basis[h] = row
                break
            b = basis[h]
            v = {k:b[h]*row.get(k,0)-row[h]*b.get(k,0) for k in row.keys() | b.keys()}
            d = gcd(*v.values())
            row = {k:m//d for k, m in v.items() if m}
    return len(basis)


def replay(weight, target):
    sets = defaultdict(list)
    for word in chains(weight):
        z = sum(a-b for a,b in word)
        if z in (target, target+2):
            sets[len(word), z].append(bracket_boundary(tuple(sorted(word))))
    counts = {}
    for deg in sorted({i for i,z in sets}):
        a, b = sets[deg,target], sets[deg,target+2]
        counts[deg] = {'weight_dimensions':[len(a),len(b)], 'boundary_ranks':[rank(a),rank(b)]}
    return counts


if __name__ == "__main__":
    print(json.dumps({"M":replay(7,1),"R":replay(8,0)},indent=2))

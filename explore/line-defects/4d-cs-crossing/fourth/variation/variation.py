"""Finite checks of the fourth-order angular Ward argument. See README.md."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

import sympy as s

here = Path(__file__).resolve().parent
N, x, y, z = s.symbols('N x y z')
pi = s.pi
gamma = N**2/144 + N**2/(48*pi**2) + s.Rational(1, 24)


def admissible(vertices, edges):
    """Connected, trivalent after adding legs, full exterior bound."""
    possible = tuple(combinations(range(vertices), 2))
    sets = [frozenset(group) for size in range(2, vertices+1)
            for group in combinations(range(vertices), size)]
    for graph in combinations(possible, edges):
        deg = tuple(sum(i in e for e in graph) for i in range(vertices))
        if max(deg) > 3:
            continue
        reached = {0}
        for _ in range(vertices-1):
            for a, b in graph:
                if a in reached or b in reached:
                    reached.update((a, b))
        if len(reached) < vertices:
            continue
        if any(2*sum(a in sub and b in sub for a, b in graph)
               >= 3*(len(sub)-1) for sub in sets):
            continue
        yield graph, deg


def links():
    """Counts are labeled internal graphs with unordered attachment choices."""
    four = Counter()
    for v in (2, 4, 6):
        for graph, deg in admissible(v, (3*v-4)//2):
            if v == 6:
                assert sorted(deg) == [2, 2, 2, 2, 3, 3]
                assert deg.count(2) > len(graph) - (v-1)
            if v == 4:
                assert sorted(deg) == [2]*4
                assert (len(graph)-(v-1)) % 2
            four[v] += 1
    line = Counter()
    for v in range(1, 6):
        m = 6-v
        e = (3*v+m-2)//2-m
        if e < 0:
            continue
        for graph, deg in admissible(v, e):
            for legs in combinations(range(v), m):
                rem = tuple(3-deg[i]-(i in legs) for i in range(v))
                if min(rem) < 0:
                    continue
                assert sum(rem) == 2
                if v == 3:
                    assert sorted(deg) == [1, 1, 2]
                    assert rem == tuple(int(d == 1) for d in deg)
                    line['chain'] += 1
                else:
                    assert v == 4 and deg == (2,)*4
                    line['adjacent' if legs in graph else 'opposite'] += 1
    assert line == {'chain': 3, 'adjacent': 12, 'opposite': 6}
    return dict(four), dict(line)


def jet_operators():
    """Use monomials with independent noncommuting input labels, strip [a,b]."""
    b, c, d = s.symbols('b c d')
    basic = s.sympify(json.loads((here/'signs.json').read_text())['chain_commutator'],
                      locals={'N': N})
    assert s.expand(basic-2*gamma) == 0
    # T_j(f,g) is the jth-derivative insertion in the principal pair of contacts.
    def val(p, j):
        return s.diff(p, z, j).subs(z, 0)
    def tree(p, q, j):
        return val(p, j)*val(q, 0)+val(p, 0)*val(q, j)-val(p*q, j)
    def loop(p, q):
        return basic*val(p, 1)*val(q, 1)
    def check(p, q):
        return s.expand(loop(p, q)+gamma*tree(p, q, 2))
    rows = []
    for i in range(4):
        p, q = z**i, z**(3-i)
        assert tree(p, q, 1) == 0
        assert check(p.diff(z), q) == check(p, q.diff(z)) == 0
        # E+sD. At order three the two tree contacts have a crossed
        # product of first and second derivatives from different slots.
        ang = (d*tree(p, q, 3) + c*b*(val(p, 1)*val(q, 2)+val(p, 2)*val(q, 1))
               + c*(loop(p.diff(z), q)+loop(p, q.diff(z))))
        ang = ang.subs(b, gamma)
        assert s.expand(ang-(d-c*gamma)*tree(p, q, 3)) == 0
        if i in (1, 2):
            assert s.expand(s.solve(ang, d)[0]-c*gamma) == 0
        rows.append(str(s.factor(ang)))
    return rows


def matrix():
    data = json.loads((here.parent/'k4'/'identity.json').read_text())
    assert data['u'] == data['v'] == 0
    right = s.Matrix([s.sympify(data['perpendicular'][j], locals={'N': N})
                      for j in ('P', 'I')])
    cubic = s.Matrix([N**2*x**2/4-x+s.Rational(1, 2)+1/(2*N**2),
                      -N*x**2/4+N*x/2+x/(2*N)-N/6-2/(3*N)-1/(6*N**3)])
    quadratic = s.Matrix([N*x/2-1/N, (1+1/N**2-x)/2])
    linear = s.Matrix([1, -1/N])
    fourth = (right+3*N/2*cubic.subs(x, y).integrate((y, s.Rational(1, 2), x))).applyfunc(s.expand)
    coeff = [s.Matrix([0, 1]), linear, quadratic, cubic, fourth]
    for j in range(1, 5):
        assert (coeff[j].diff(x)-(j-1)*N/2*coeff[j-1]).applyfunc(s.expand) == s.zeros(2, 1)
    # Shift z = u + N x hbar/2. The two amplitudes are independent of x,
    # and the swap coefficient equals hbar/u times the identity coefficient.
    framed = [coeff[0]]
    for k in range(1, 5):
        row = sum((coeff[j]*s.binomial(-j, k-j)*(N*x/2)**(k-j)
                   for j in range(1, k+1)), s.zeros(2, 1)).applyfunc(s.expand)
        assert x not in row.free_symbols
        assert s.expand(row[0]-framed[-1][1]) == 0
        framed.append(row)
    return {'quantum_P_I': list(map(str, fourth)),
            'ordinary_P_I': list(map(str, (fourth-8*gamma*quadratic).applyfunc(s.expand))),
            'framed_P_I': [list(map(str, v)) for v in framed]}


if __name__ == '__main__':
    bulk, line = links()
    out = {'bulk_by_vertices': bulk, 'ward_shapes': line, 'cubic_jet_equations': jet_operators(),
           **matrix()}
    (here/'variation.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out, indent=2))

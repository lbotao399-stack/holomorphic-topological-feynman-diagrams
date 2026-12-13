"""Finite structural checks for higher.md, including a direct Wick sum."""
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
import json

import sympy as s

from variation import admissible, N, x

base = Path(__file__).resolve().parent
R = s.Rational


def cycle(h, variant=False):
    v = 2*h+2
    extra = [(i, i+h+1) for i in range(h-1)]
    if variant:
        assert h == 2
        return ((0, 1), (0, 2), (0, 3), (1, 5), (2, 5), (3, 4), (4, 5))
    return tuple(sorted([(i, i+1) for i in range(v-1)] + [(0, v-1)] + extra))


def check_small(h):
    graphs = {g for g, deg in admissible(2*h+2, 3*h+1)}
    counts = []
    for g in ([cycle(h)] if h == 1 else [cycle(h), cycle(h, True)]):
        orbit = {tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in g))
                 for p in permutations(range(2*h+2))}
        assert orbit <= graphs
        counts.append(len(orbit))
        graphs -= orbit
    assert not graphs
    return counts


def orientations(g, h, sample=False):
    """Check K T J = J/2, and compute the expectation by Laplace minors."""
    rows = range(3*h+1)
    D = s.Matrix([[int(j == a)-int(j == b) for j in range(2*h+1)] for a, b in g])
    T = s.diag(*(e*e+3*e+7 for e in rows))
    full = D*(D.T*T*D).inv()*D.T/2
    totals = {'assignments': 0, 'independent': 0, 'nonzero_wick_summands': 0}
    choices = [tuple(g.index((i, i+1)) for i in range(0, 2*h+2, 2))] if sample else combinations(rows, h+1)
    for A in choices:
        totals['assignments'] += 1
        basis = D[A, :].nullspace()
        if len(basis) != h:
            continue
        totals['independent'] += 1
        M = [e for e in rows if e not in A]
        K, Tm, J = full[M, M], T[M, M], D[M, :]*s.Matrix.hstack(*basis)
        assert K*Tm*J == J/2
        assert (K-Tm.inv()/2)*Tm*J == s.zeros(2*h, h)

        @cache
        def gaussian(indices):
            if len(indices) % 2:
                return 0
            if not indices:
                return 1
            return sum(K[indices[0], indices[k]]*gaussian(indices[1:k]+indices[k+1:])
                       for k in range(1, len(indices)))

        total = 0
        for S in combinations(range(2*h), h):
            C = tuple(i for i in range(2*h) if i not in S)
            if not gaussian(S):
                continue
            term = ((-1)**(h+sum(S)-h*(h-1)//2)*J[S, :].det()*J[C, :].det()
                    * gaussian(S)*gaussian(C))
            total += term
            if term:
                totals['nonzero_wick_summands'] += 1
        assert total == 0
        if sample and totals['nonzero_wick_summands']:
            totals['first_nontrivial_A'] = A
            break
    if sample:
        assert totals['nonzero_wick_summands']
    return totals


def cocycles(h):
    """Rational ranks on all ordered positive-index triples at even order."""
    I = s.eye(h-1)
    p, jordan, trace = (s.zeros(0, h-1) for _ in range(3))
    for i in range(1, h):
        p = p.col_join(I[i-1, :]-I[h-i-1, :])
        for_sym = I[i-1, :]+I[h-i-1, :]
        jordan = jordan.col_join(for_sym)
        trace = trace.col_join(for_sym)
        for j in range(1, h-i):
            k = h-i-j
            diff = I[i-1, :]-I[j-1, :]
            p = p.col_join(diff)
            jordan = jordan.col_join(diff)
            trace = trace.col_join(I[i-1, :]+I[j-1, :]+I[k-1, :])
    assert p.nullspace() == [s.ones(h-1, 1)]
    assert not jordan.nullspace()
    assert not trace.nullspace()
    z = s.Symbol('z')
    for i in range(1, h):
        u, v = z**i, z**(h-i)
        assert (u.diff(z, h)*v+v.diff(z, h)*u-(u*v).diff(z, h)) == -s.factorial(h)
    return {'input_pairs': h-1, 'ordered_triples': (h-1)*(h-2)//2,
            'nullities_bracket_jordan_trace': [1, 0, 0]}


def angular():
    data = json.loads((base/'variation.json').read_text())
    framed = [s.Matrix([s.sympify(v, locals={'N': N}) for v in row])
              for row in data['framed_P_I']]
    fourth = s.Matrix([s.sympify(v, locals={'N': N, 'x': x}) for v in data['quantum_P_I']])
    fifth = s.zeros(2, 1)
    for j in range(1, 5):
        fifth += s.binomial(4, j)*(N/2)**j*(x**j-R(1, 2)**j)*framed[5-j]
    fifth = fifth.applyfunc(s.expand)
    assert fifth.subs(x, R(1, 2)) == s.zeros(2, 1)
    assert (fifth.diff(x)-2*N*fourth).applyfunc(s.expand) == s.zeros(2, 1)
    # Check transport on independent constants through arbitrary represented degree.
    shift = s.Symbol('shift')
    c = s.symbols('c0:26')
    row = c[1]
    for j in range(2, len(c)):
        prev, row = row, sum(s.binomial(j-1, k-1)*shift**(j-k)*c[k] for k in range(1, j+1))
        assert s.expand(s.diff(row, shift)-(j-1)*prev) == 0
    return {'transport_through': len(c)-1, 'fifth_variation_P_I': list(map(str, fifth))}


if __name__ == '__main__':
    out = {'bulk_orbit_sizes': {h: check_small(h) for h in (1, 2)},
           'all_orbit_representatives': [orientations(cycle(1), 1), orientations(cycle(2), 2),
                                          orientations(cycle(2, True), 2)],
           'higher_loop_samples': {h: orientations(cycle(h), h, sample=True) for h in (4, 6)},
           'cocycles': {h: cocycles(h) for h in range(2, 22, 2)},
           **angular()}
    raw = json.dumps(out, indent=2)+'\n'
    (base/'higher.json').write_text(raw)
    print(raw, end='')

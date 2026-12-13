"""A second determining test, including every original color at order six."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import permutations, product
from math import factorial
from pathlib import Path
import json
import sys

import sympy as s

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))
import calculate


@cache
def trace(words, a, b):
    """Descending powers from 0. At a,b put E12,E21. Else E11-I/N."""
    if len(words) == 1:
        w, = words
        k = (w.index(b)-w.index(a)-1) % 4
        assert 0 <= k <= 2
        # (-1/N)^k (1-1/N)^(2-k)
        return (int(k == 0), k-2, 1)
    assert len(words) == 2
    return (1, -1) if tuple(sorted((a,b))) in words else ()


def check_colors():
    hits, nonempty = Counter(), Counter()
    minima = {}
    digest = sha256()
    def tensor(rows, odd, name):
        for a,b in permutations(range(4), 2):
            out = Counter()
            for word, terms in rows:
                for neg, coefficient in enumerate(trace(word, a, b)):
                    for degree, value in terms:
                        out[degree + odd - neg] += coefficient*value
            terms = sorted((p, int(v)) for p,v in out.items() if v)
            assert all(p > 0 for p,v in terms)
            if terms:
                minima[name] = min(minima.get(name, 100), terms[0][0])
                nonempty[name] += 1
            hits[name] += 1
            digest.update((str(terms)+'\n').encode())
    def as_rows(table):
        return [(tuple(tuple(w) for w in row['trace']), row['rank_coefficients']) for row in table]
    six = json.loads((BASE/'census/six_loop_colors.json').read_text())
    assert len(six) == 4420
    for graph in six:
        tensor(as_rows(graph['bare']), 0, 'six_bare')
    four = json.loads((BASE/'census/four_loop_quadratic_colors.json').read_text())
    assert len(four) == 50
    for graph in four:
        for key, odd in [('one_order_two', 0), ('two_order_one', 2)]:
            for placement in graph[key]:
                tensor(as_rows(placement['tensor']), odd, 'four_'+key)
    for shape in calculate.SHAPES:
        for orders in product(range(5), repeat=6):
            if sum(orders) != 4:
                continue
            odd = tuple(i for i,k in enumerate(orders) if k % 2)
            color = calculate.original_colour(shape, odd)
            assert all(v.denominator == 1 for c in color.values() for v in c.values())
            rows = [(w, list(c.items())) for w,c in color.items()]
            tensor(rows, len(odd), 'two_theta')
    assert sum(hits.values()) == (4420+2750+252)*12
    # The two Js are interchangeable in color, though the momenta need not agree.
    return dict(checks=hits, nonempty=nonempty, minimum_surviving_power=minima,
                labelled_checks=2*sum(hits.values()), normalized_sha256=digest.hexdigest())


def trees():
    N, b, c, d, u, v = s.symbols('N b c d u v')
    # Sparse blocks, with the common remaining scalar on N-2 coordinates.
    I = (s.eye(2), s.S.One)
    J = (s.diag(1,0)-s.eye(2)/N, -1/N)
    E = (s.Matrix([[0,1],[0,0]]), s.S.Zero)
    F_ = (s.Matrix([[0,0],[1,0]]), s.S.Zero)
    def tr(a):
        return s.trace(a[0])+(N-2)*a[1]
    def pair(a,b):
        return tr((a[0]*b[0], a[1]*b[1]))
    def vertex(C, S, left, right):
        A,a = left
        B,f = right
        symmetric = (A*B+B*A, 2*a*f)
        return tuple(C*x + N*b*S*(y-z*tr(symmetric)/N)
                     for x,y,z in zip((A*B-B*A, s.S.Zero), symmetric, I))
    assert s.expand(tr(J)) == 0
    rows = [pair(vertex(c,d,J,J),vertex(c,d,E,F_)),
            -pair(vertex(c,d,J,E),vertex(c,d,J,F_)),
            pair(vertex(u,-v,J,F_),vertex(1,0,J,E))]
    all_rank = [s.expand(row) for row in rows]
    constant = [s.expand(row.subs(N,0).subs(b**2,-s.Rational(1,4))) for row in all_rank]
    assert not any(row.has(s.zoo, s.nan) for row in constant)
    assert s.expand(sum(constant)-((c-2*b*d)**2).expand().subs(b**2,-s.Rational(1,4))+u-2*b*v) == 0
    t = [F(1), F(1)]
    for k in range(2, 101):
        t.append(sum(t[i]*t[k-i] for i in range(1,k))/(2**k-2))
        assert t[k] == F(1,factorial(k))
    coefficient = [(-1)**(k//2)*t[k] for k in range(len(t))]
    assert coefficient[6] == F(-1,720)
    return dict(tree_variables='c=C(x), d=S(x), u=C(2x), v=S(2x), b^2=-1/4',
                signed_pairings=list(map(str, all_rank)), constant_pairings=list(map(str, constant)),
                recurrence_through=100, normalized_through_six=list(map(str, coefficient[:7])))


def atan_pair(i):
    lo = sum(F((-1)**j, i**(2*j+1)*(2*j+1)) for j in range(10))
    return (lo, lo+F(1, 21*i**21))


def remainders():
    record = json.loads((BASE/'links/repeated.json').read_text())
    finite = [F(q) for q in record['finite_channels']['0']]
    tail = [-x for x in finite]
    tail[0] -= F(1,720)
    assert all(x+y == (F(-1,720) if i==0 else 0)
               for i,(x,y) in enumerate(zip(finite,tail)))
    a,b = atan_pair(5)
    c,d = atan_pair(239)
    pi = (16*a-4*d, 16*b-4*c)
    lo = sum(v*pi[int(v<0)]**(2*i) for i,v in enumerate(tail))
    hi = sum(v*pi[int(v>=0)]**(2*i) for i,v in enumerate(tail))
    scale = 10**12
    lower = int(lo*scale)
    upper = int(hi*scale)+1
    assert F(lower,scale) < lo < hi < F(upper,scale)
    assert 0 < lower and upper == lower+1
    data = json.loads((BASE/'quadratic/assembly.json').read_text())
    ladder, zero = map(F,data['ladders_divided_by_epsilon_pi_nu_cubed']['0'])
    p,q = map(F, data['known_detector_divided_by_64_epsilon_pi_nu_cubed']['0'])
    assert not zero
    bare = [64*(F(-1,720)-p)+ladder,-64*q]
    return {'finite': list(map(str,finite)), 'normalized_pending': list(map(str,tail)),
            'positive_pending_open_bounds': [str(F(lower,scale)),str(F(upper,scale))],
            'graphs_and_assignments': record['pending_including_mixed'],
            'entire_bare_before_dividing_by_64': list(map(str,bare))}


if __name__ == '__main__':
    print(json.dumps({'colors':check_colors(), 'tree':trees(), 'consequences':remainders()},
                     indent=2, sort_keys=True))

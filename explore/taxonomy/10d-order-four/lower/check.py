"""Census, left-derivative and current checks for the two directed colour cycles."""
from itertools import combinations
from fractions import Fraction as Q
from flint import fmpz_mat, fmpq_mat
from math import prod
from random import Random
import json

from wheel_word import CORE, HERE, diagrams, fan, spokes, alternant, integrate
import sys

sys.path[:0] = [str(HERE.parents[1] / '10d-order-three'), str(CORE / 'high-four/census')]
from third_order import wick, GraphAlg, permutation_sign
from certificate import load, rooted
from integrate import sign


def census():
    ring = []
    count = 0
    for g in load(5):
        for root in g['roots']:
            if root['degree'] != 4:
                continue
            assert root['internal'] == 'cycle'
            count += 1
            edges = rooted(5, g, root['vertex'])['edges']
            degree = [0]*17
            at = []
            for i, j in edges:
                if j == 17:
                    at.append(i)
                else:
                    degree[i] += 1
                    degree[j] += 1
            if min(degree) == 2:
                assert max(degree) == 2
                ring.append((g['index'], root['stabilizer']))
    assert count == 4526 and len(ring) == 1 and ring[0][1] == 2
    return dict(classes=count, ring=ring[0][0], automorphisms=2)


def sign_checks():
    out = []
    for n in range(2, 13):
        m = 4*n+1
        d = list(range(0,4*n,4))
        edges = [(j, (j+1) % m) for j in range(m)]+[(j,m) for j in d]
        ga = GraphAlg(m, edges)
        t = [i for i in range(m+n) if i not in d]
        b = fmpz_mat([[int(u == i) - int(v == i) for i in range(m)]
                      for u,v in (edges[j] for j in t)])
        sigma = permutation_sign(t+d)*int(b.det())
        assert sigma == (-1)**n
        tested = 0
        for r in range(n):
            binding = [(r-j) % n for j in range(n)]
            # The repository's flag order at each spoke interchanges spoke and rim.
            # One minus per vertex carrying a spoke therefore corrects the colour.
            colour = (-1)**n * (-1)**n
            for s in range(3*n+1):
                rotated = [(s+i) % (3*n+1) for i in range(3*n+1)]
                value = sigma * (-1)**n * colour * wick(ga,n,binding) * permutation_sign(rotated)
                assert value == (-1)**(n*(n+1)//2 + (n-1)*r + n*s)
                tested += 1
        out.append([n, tested])
    return out


def direct(src, t):
    """Resolve original vertex equations. Use a grounded matrix, no tree averaging."""
    arcs = [0, 4, 8, 12]
    edges = [(j,(j+1) % 17) for j in range(17)] + [(j,17) for j in arcs]
    b = fmpq_mat([[int(u == i) - int(v == i) for i in range(17)] for u,v in edges])
    scaled = fmpq_mat([[b[e,j]/t[e] for j in range(17)] for e in range(21)])
    laplace = b.transpose()*scaled
    entries = iter(src)
    rhs = fmpq_mat([(0,)*5 if i in arcs else next(entries) for i in range(17)])
    y = scaled*laplace.solve(rhs)
    u = laplace.det()*prod(t)
    # d y from differentiating y = t^{-1} B phi at fixed source, radial gauge t_0.
    response = scaled*laplace.inv()*scaled.transpose()
    jac = fmpq_mat([[y[e,j] * (response[a,e] * t[e] - int(a == e))/t[e]
                     for e in range(1,21)] for a in arcs for j in range(5)])
    return jac.det()*u**9/t[0], u, [[y[17+i,j]*u for j in range(5)] for i in range(4)]


def check():
    stats = census()
    checks = sign_checks()
    letters = (1,2,3)*3 + (2,4,5,1)
    src = [tuple(int(i == letter) for i in range(1,6)) for letter in letters]
    (s, graph, flow, p), = diagrams(src)
    assert s == 0
    U, z = spokes(graph, flow, p.context())
    assert all(sum(v[j] for v in z) == sum(x[j] for x in src)*U for j in range(5))
    rng = Random(454)
    tests = 0
    for _ in range(3):
        t = rng.sample(range(1, 51), 21)
        for rev in [False, True]:
            for r in range(13):
                # Reversal of ring by i -> 12-i mod 17.
                rows = src[r:]+src[:r]
                if rev:
                    at = [i for i in range(17) if i not in (0,4,8,12)]
                    rows = [rows[at.index((12-i)%17)] for i in at]
                    times = [t[(11-i)%17] for i in range(17)] + t[-4:][::-1]
                else:
                    times = t
                cofactor, den, currents = direct(rows,times)
                assert den == U(*t)
                if r == 0:
                    assert cofactor == (-1)**rev*p(*t) != 0
                    for i in range(4):
                        assert currents[3-i if rev else i] == [v(*t) for v in z[i]]
                else:
                    assert not cofactor
                tests += 1
    records = []
    values = []
    for i in range(5):
        mark = alternant(z, ((i,), (), (), ()))
        triple, counts = integrate(p*mark,10)
        values.append(triple)
        records.append(dict(direction=i+1, terms=counts, triple=list(map(str, triple)),
                            sign=sign(*triple)))
    minors = {}
    for ids in combinations(range(5), 3):
        a = fmpq_mat([[str(q) for q in values[i]] for i in ids])
        assert a.det()
        minors[''.join(str(i+1) for i in ids)] = str(a.det())
    bare, _ = integrate(p, 9)
    return dict(**stats, wick=checks, full_determinants=tests, coordinates=letters,
                colour_assignments=104, surviving=8, numerator_terms=len(p),
                bare_before_antisymmetry=list(map(str,bare)), entries=records, minors=minors)


if __name__ == '__main__':
    print(json.dumps(check(),indent=2))

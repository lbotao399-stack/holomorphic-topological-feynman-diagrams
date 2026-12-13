"""Rebuild signed coefficients by polynomial differentiation and exact positive bounds."""
from collections import Counter
from functools import cache
from hashlib import sha256
from math import isqrt, lcm, prod
from pathlib import Path
from runpy import run_path
import json

import networkx as nx
from flint import fmpq as Q, fmpq_mat, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
CUBE = run_path(str(HERE/'2026-12-13-two-series.py'))
DATA = CUBE['SOURCE']
RING = fmpz_mpoly_ctx.get(tuple(f'r{i}' for i in range(9)))
T = RING.gens()
SCALE = 10**20


def doubled(p):
    return tuple(2*(v+1)+int(i<2) for i, v in enumerate(p))


def margin(a, pole, loops, subsets):
    assert len(a) == 9 and min(a)>0 and sum(a)==4*pole
    m = min(sum(a[j] for j in ids)-pole*k
            for k, ids in zip(loops[1:-1], subsets[1:-1], strict=True))
    assert m > 0
    return m


def sqrt_floor(x):
    # Exact comparison certifies the integer even independently of the root routine.
    n, d = int(x.p)*SCALE**2, int(x.q)
    t = isqrt(n//d)
    assert t*t*d <= n < (t+1)**2*d
    return t


def sector_lower(a, incidence):
    # The first moment in the tilted measure uses one weighted Laplacian
    # determinant per largest-edge choice instead of the sum over 75 or 81 trees.
    value = 0
    for j in range(9):
        mass = prod(Q(4, w) for k, w in enumerate(a) if k!=j)
        prior = prod(Q(52, 11*w) for k, w in enumerate(a) if k!=j)
        resist = [Q(11*w, 11*w+52) if k!=j else Q(1) for k, w in enumerate(a)]
        scaled = fmpq_mat([[x/r for x, r in zip(row, resist)] for row in incidence])
        mean = prior*prod(resist)*(scaled*fmpq_mat(incidence).transpose()).det()
        value += sqrt_floor(mass**15/mean**13)
    return value


def orbit_maps(edges):
    g = nx.Graph()
    for i, (x,y) in enumerate(edges):
        g.add_edge(x, y, marked=i<2, idx=i)
    lookup = nx.isomorphism.GraphMatcher(g, g, edge_match=lambda a,b: a['marked']==b['marked'])
    return [tuple(g[v[x]][v[y]]['idx'] for x,y in edges)
            for v in lookup.isomorphisms_iter()]


def family(code, packet, witnesses, receipt):
    edges = packet['edges']
    terms, table, loops, subsets = CUBE['topology'](edges)
    assert len(terms)==packet['trees']
    U = RING.from_dict({tuple(v//2 for v in term): 1 for term in terms})
    maps = orbit_maps(edges)
    vertices = sorted(set(v for edge in edges for v in edge))
    incidence = [[int(i==x)-int(i==y) for x, y in edges] for i in vertices[1:]]
    ratio = Q({'59':131, '286':19, '383':35}[code], 192)

    @cache
    def canonical(p):
        return min(tuple(p[j] for j in image) for image in maps)

    @cache
    def bounds(p):
        a = doubled(p)
        m = margin(a, 13, loops, subsets)
        h = CUBE['tropical'](table, a, 13)
        first = CUBE['moment'](table, a, Counter(terms), 1)
        assert h < first < len(terms)*h
        old = sector_lower(a, incidence)
        new = sqrt_floor(h**15/first**13)
        upper = h-(first-h)/len(terms)
        assert max(old,new)<SCALE*upper
        return m, old, SCALE*h, max(old, new), SCALE*upper

    coefficients = {}
    for twice, *_, channel in packet['rows']:
        p = tuple(int(b)//2-1 for b in twice)
        assert doubled(p)==tuple(twice) and canonical(p)==p and p not in coefficients
        c = list(map(Q, channel))
        assert c[1]==c[0]*ratio and (code=='383' or not c[3])
        coefficients[p] = c

    results = {}
    checks = {}
    for degree, reference in receipt.items():
        j = int(degree)//2
        witness = witnesses.get(degree)
        if witness is None:
            assert (code,degree)==('383','0')
            den = lcm(*(int(c[0].q) for c in coefficients.values()))
            primitive = {}
        else:
            den = witness['denominator']
            primitive = {tuple(map(int,k)): row for k,row in witness['powers'].items()}
        assert den>0 and all((den*c[j]).q==1 for c in coefficients.values())
        polynomial = RING.from_dict({p:-int(den*c[j]) for p,c in coefficients.items()})
        assert all(len(v)==8 and all(type(x)==int for x in v) for v in primitive.values())
        primitive_margin = min((margin(doubled(p),11,loops,subsets) for p in primitive),
                               default=None)
        # Subtract twice the full product-rule derivative after clearing U^(13/2)
        # and the common square-root numerator.
        for i in range(8):
            field = T[i]*RING.from_dict({p:v[i] for p,v in primitive.items()})
            polynomial -= 2*U*field.derivative(i)-11*field*U.derivative(i)
            if i<2:
                polynomial -= U*(field//T[i])
        collected = Counter()
        for monomial, c in polynomial.terms():
            p = tuple(map(int, monomial))
            collected[canonical(p)] += int(c)
        assert min(collected.values())>=0 and max(collected.values())>0
        positive = sorted((p,n) for p,n in collected.items() if n)
        digest = sha256(json.dumps(positive,separators=(',',':')).encode()).hexdigest()
        values = [Q(0)]*4
        final_margin = 52
        for p, n in positive:
            m, *estimates = bounds(p)
            final_margin = min(m, final_margin)
            for k, estimate in enumerate(estimates):
                values[k] += Q(n,den)*estimate
        assert 0 < values[0] <= values[2] < values[3] < values[1]
        computed = dict(primitive_rows=len(primitive),
                        minimum_primitive_margin_twice=primitive_margin,
                        positive_rows=len(positive), residual_sha256=digest,
                        minimum_final_margin_twice=final_margin)
        assert computed == reference
        results[degree] = values
        checks[degree] = dict(primitive_rows=len(primitive), positive_rows=len(positive),
                              residual_sha256=digest)
    results['2'] = [z*ratio for z in results['0']]
    return results, checks


def interval(low, high):
    return [int(low.p)//int(low.q), -(-int(high.p)//int(high.q))]


if __name__ == '__main__':
    table = json.loads((DATA/'two.json').read_text())
    certificates = json.loads((DATA/'fixed/witnesses.json').read_text())
    control = json.loads((DATA/'fixed/verified.json').read_text())
    assert set(table)==set(certificates)==set(control['certificates'])=={'59','286','383'}
    totals = {str(j): [Q(0)]*4 for j in (0,2,4,6)}
    checks = {}
    for base, packet in table.items():
        record = control['certificates'][base]
        assert set(record)==({'0','4','6'} if base=='383' else {'0','4'})
        entries, checks[base] = family(base, packet, certificates[base], record)
        for j, nums in entries.items():
            totals[j] = [a+b for a,b in zip(totals[j], nums, strict=True)]
    first = {j:interval(*lst[:2]) for j,lst in totals.items()}
    better = {j:interval(*lst[2:]) for j,lst in totals.items()}
    assert SCALE==control['scale'] and first==control['negative_coefficients_between']
    print(json.dumps(dict(checks=checks, scale=SCALE, reproduced=first, strengthened=better),
                     indent=2))

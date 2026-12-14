"""Exact four-loop contraction of all decorated planar traceless-projector terms."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import prod, factorial
from operator import itemgetter
from pathlib import Path
import json

from flint import fmpz_mpoly_ctx, fmpq

from colour import catalogue, prepare, colour, current_minor
from chart import point
from minor import columns
import periods

TOTALS = fmpz_mpoly_ctx.get(tuple(f'x{i}' for i in range(9)))
SCALE = factorial(7)**4


def integrate_segments(p, bare, z):
    """First lift the time offsets in the colour polynomial through the Dirichlet integral."""
    groups = defaultdict(dict)
    for b, c in z.terms():
        assert sum(b) == 8 and sum(b[9:]) <= 2
        groups[tuple(b[9:])][tuple(b[:9])] = int(c)
    terms = list(bare.terms())
    offsets = [i for chain in p.chains for i in chain[1:]]
    assert len(offsets) == 4
    acc = TOTALS.constant(0)
    for r, coeff in groups.items():
        means = Counter()
        for b, c in terms:
            a = list(b)
            for i, v in zip(offsets, r):
                a[i] += v
            num = int(c)*SCALE
            den = 1
            h = []
            for chain in p.chains:
                n = len(chain)-1 + sum(a[i] for i in chain)
                h.append(n)
                if len(chain) > 1:
                    num *= prod(factorial(a[i]) for i in chain)
                    den *= factorial(n)
            assert num % den == 0
            means[tuple(h)] += num // den
        acc += TOTALS.from_dict(coeff) * TOTALS.from_dict(means)
    return acc


def prism_table():
    """Read the archived exact pole-nine periods. No regeneration or table edits."""
    with open(Path(periods.TABLES_OUT) / 'prism_q9.json') as f:
        data = json.load(f)
    assert tuple(map(tuple, data['edges'])) == periods.PRISM and int(data['q']) == 9
    return {tuple(a): [fmpq(v.get(w,'0')) for w in ('1','z3','z5')] for a,v in data['values']}


def contract(p, terms, table):
    system = periods.system(9)
    values = [fmpq(0)]*3
    if p.g['core'] == 'prism':
        perm = system.map_to_family(tuple(p.core), list(range(9)), 0)
        group = [itemgetter(*(perm[i] for i in a)) for a in system.fam[0]['autos']]
        hist = Counter()
        for b, v in terms.terms():
            a = tuple(int(x)+1 for x in b)
            assert sum(a) == 36 and max(a) < 9
            hist[min(m(a) for m in group)] += int(v)
        for k,v in hist.items():
            if v:
                for j,x in enumerate(table[k]):
                    values[j] += v*x
    else:
        assert p.g['core'] in ('SP','K4')
        for b,v in terms.terms():
            a = [int(x)+1 for x in b]
            assert sum(a) == 36 and max(a) < 9
            entry = periods.period(p.core, a, 9)
            for j,w in enumerate(('1','z3','z5')):
                x = entry.get(w, 0)
                values[j] += int(v)*fmpq(x.numerator, x.denominator)
    return [q / (SCALE*p.g['aut']) for q in values]


def check():
    table = prism_table()
    records = []
    parts = defaultdict(lambda: [fmpq(0)]*3)
    for i, g in enumerate(catalogue()):
        p = prepare(g)
        z, count, possible = colour(p)
        entries = [fmpq(0)]*3
        num = nmon = 0
        if z:
            graph, flow = p.model
            bare = current_minor.numerator(graph, p.src, flow, determinant=columns)
            t = list(range(1,14))
            assert bare(*t) == point(p.model,t)
            terms = integrate_segments(p,bare,z)
            num = len(bare)
            nmon = len(terms)
            entries = contract(p,terms,table)
        core = g['core']
        parts[core] = [a+b for a,b in zip(parts[core],entries)]
        records.append(dict(index=i, skeleton=g['sk'], lengths=g['lengths'], divisor=g['aut'],
                            planar=count, choices=possible, chi=p.chi, colour=len(z),
                            bare=num, scalar=nmon, value=list(map(str,entries))))
    total = [sum(col) for col in zip(*parts.values())]
    assert total == [fmpq(-319793767,5431878144000), fmpq(4073,83825280), fmpq(0)]
    bound = sum(Fraction(1,k**3) for k in range(1,5)) + Fraction(1,32)
    upper = Fraction(str(total[0])) + Fraction(str(total[1]))*bound
    assert upper < 0
    return dict(total=list(map(str,total)), upper=str(upper),
                by_core={k:list(map(str,v)) for k,v in parts.items()}, parents=len(records),
                nonzero=sum(bool(r['scalar']) for r in records),
                terms=sum(r['scalar'] for r in records), rows=records)


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))

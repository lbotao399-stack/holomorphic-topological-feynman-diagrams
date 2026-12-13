"""Four-trace detector for the ten-cochain, using closed cycles of defining matrices."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json
import sys

import networkx as nx
import sympy as sp
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from curvature import Graph, slots, permutation_sign, grounding_sign
from curvature_check import compressed, integral


def ribbon(rows):
    """Expand f as tr(ABC)-tr(ACB) and glue the exact matrix trace pairing."""
    ix = {}
    pairing = list(range(42))
    for k,row in enumerate(rows):
        for j,e in enumerate(row):
            u = 3*k+j
            if e in ix:
                v = ix[e]
                pairing[u], pairing[v] = v,u
            else:
                ix[e] = u
    slots = [ix[j] for j in range(16,26)]
    indices = {slot:i for i,slot in enumerate(slots)}
    coeff = Counter()
    step = [0]*42
    for mask in range(1<<14):
        for k in range(14):
            a = 3*k
            if (mask>>k)&1:
                step[a:a+3] = (a+2,a,a+1)
            else:
                step[a:a+3] = (a+1,a+2,a)
        seen = 0
        blocks = []
        for i,u in enumerate(slots):
            if seen >> i & 1:
                continue
            block = [i]
            v = step[u]
            while v!=u:
                if v in indices:
                    j = indices[v]
                    block.append(j)
                    seen |= 1<<j
                v = step[pairing[v]]
            if len(block) not in (2,4):
                break
            blocks.append(tuple(block))
        else:
            if len(blocks)==4:
                pattern = tuple(sorted((tuple(sorted(b)) for b in blocks if len(b)==2)))
                coeff[pattern] += (-1)**mask.bit_count()
    return Counter({k:v for k,v in coeff.items() if v})


def color_groups(patterns):
    """Three pairs of diagonal projectors, with one unbroken directed four-cycle."""
    groups = {}
    for pairs,c in patterns.items():
        chosen = tuple(sorted(x for pair in pairs for x in pair))
        group = groups.setdefault(chosen,Counter())
        singles = tuple(i for i in range(10) if i not in chosen)
        for bits in product((0,1),repeat=3):
            first = tuple(pair[b] for pair,b in zip(pairs,bits))
            second = tuple(pair[1-b] for pair,b in zip(pairs,bits))
            key = tuple(sorted(first)),tuple(sorted(second))
            group[key] += 24*c*permutation_sign(first+second+singles)
    return groups


def evaluate(row):
    graph = Graph(14,row['edges'])
    outputs,rows = slots(graph)
    source = [(v,e) for v,legs in enumerate(rows) for e in legs]
    target = [(v,e) for e,pair in enumerate(graph.edges) for v in pair]
    target.extend((v,graph.ne+j) for j,v in enumerate(outputs))
    chi = permutation_sign([source.index(h) for h in target])
    signs = {grounding_sign(graph,v,outputs,rows) for v in outputs}
    assert signs=={chi}
    sign = signs.pop()
    ng = nx.Graph(graph.edges)
    aut = sum(1 for _ in nx.isomorphism.GraphMatcher(ng,ng).isomorphisms_iter())
    patterns = ribbon(rows)
    groups = color_groups(patterns)
    total = [Fraction(),Fraction()]
    count = 0
    for chosen,counts in groups.items():
        reduced,paths,differences,basis_sign,singles = compressed(graph,outputs,chosen)
        weight = 0
        for (a,b),c in counts.items():
            if c:
                diff = [differences[i] for i in a+b]
                columns = [e for e,_ in diff]+[path[0] for path in paths]
                dets = prod(int(fmpz_mat([v for _,v in diff[j:j+3]]).det()) for j in (0,3))
                weight += c*permutation_sign(columns)*dets
        if weight:
            count += 1
            factor = Fraction(sign*basis_sign*weight,aut)
            for i,v in enumerate(integral(reduced,paths,singles)):
                total[i] += factor*v
    return dict(index=row['index'],sign=sign,aut=aut,patterns=len(patterns),groups=count,
                value=list(map(str,total)))


def closure(coefficient, cycle):
    """Compute the alternating Chevalley--Eilenberg sum on traceless matrices."""
    def unit(i,j):
        a = sp.zeros(n)
        a[i-1,j-1] = 1
        return a
    n = 8 if cycle else 5
    h = [unit(i,i)-sp.eye(n)/n for i in range(1,4)]
    if cycle:
        labels = [4,5,6,7,8,4]
        last = [unit(i,j) for i,j in zip(labels,labels[1:])]
    else:
        diagonal = unit(4,4)-unit(5,5)
        last = [unit(4,5),unit(5,4),diagonal,diagonal,diagonal]
    matrices = h+h+last
    assert all(sp.trace(a)==0 for a in matrices)
    standard = [tuple(int(i==j) for i in range(5)) for j in range(5)]
    p = [standard[0]]*3+[standard[1]]*3+standard[2:]+[(0,0,1,2,3),(-3,-3,-2,-3,-4)]
    assert all(sum(col)==0 for col in zip(*p))
    terms = []
    for i,j in combinations(range(11),2):
        bracket = matrices[i]*matrices[j]-matrices[j]*matrices[i]
        if bracket.is_zero_matrix:
            continue
        assert i>=6
        keep = [v for v in range(6,11) if v not in (i,j)]
        # The bracket can move past six commuting slots without a sign.
        q = [tuple(x+y for x,y in zip(p[i],p[j]))]+[p[v] for v in keep]
        determinant = int(fmpz_mat([v[2:] for v in q[:3]]).det())
        cyclic = sum(sp.trace(bracket*matrices[r]*matrices[s]*matrices[t])
                     for r,s,t in permutations(keep))
        term = coefficient*(-1)**(i+j)*determinant**3*int(cyclic)
        terms.append(dict(indices=[i,j],cyclic_trace=int(cyclic),
                          determinant=determinant,term=str(term)))
    value = sum(Fraction(t['term']) for t in terms)
    assert (len(terms),value)==((5,Fraction(-1,72)) if cycle else (7,Fraction(-1,36)))
    return dict(momenta=p, pairs=55, nonzero=terms,value=str(value))


def run():
    rows = [json.loads(s) for s in (HERE.parent/'rooted.jsonl').read_text().splitlines()]
    vals = []
    for row in rows:
        if row['family']=='bulk3_5':
            vals.append(evaluate(row))
    totals = [sum(Fraction(v['value'][i]) for v in vals) for i in (0,1)]
    assert len(vals)==83 and totals==[Fraction(1,4320),0]
    return dict(graphs=vals,total=list(map(str,totals)), sl8_cycle=closure(totals[0],True),
                sl5_block=closure(totals[0],False))


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))

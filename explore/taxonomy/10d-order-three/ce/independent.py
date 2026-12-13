"""Separate trace-word contraction and full five-coordinate integrations."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations,permutations,product
from pathlib import Path
import json
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from third_order import ThreeLoopPolynomial, integrate, permutation_sign
from htk import Graph
from htk.series import series_chains


def trace_words(edges):
    """Join traces across a tree, then cut or join each of the three chords."""
    g = Graph(14,edges)
    outputs = [i for i in range(14) if g.degree(i)==2]
    legs = [tuple(([16+outputs.index(v)] if v in outputs else [])+
                  [j for j,e in enumerate(edges) if v in e]) for v in range(14)]
    order = [(e,v) for v,trip in enumerate(legs) for e in trip]
    canonical = [(e,v) for e,pair in enumerate(edges) for v in pair]
    canonical.extend((16+i,v) for i,v in enumerate(outputs))
    wick = permutation_sign([order.index(a) for a in canonical])
    # Reindex internal generators by their endpoints. A bridge between two
    # traces joins the two residual words in the orientation displayed.
    tree = set(g.spanning_tree())
    def expand(v,parent):
        local = legs[v]
        singles = []
        for e in local:
            if e==parent:
                continue
            if e in tree:
                a,b = edges[e]
                singles.append(expand(a+b-v,e))
            else:
                singles.append({(e,):1})
        if parent is not None:
            if local.index(parent)==1:
                singles.reverse()
            out = Counter()
            for (a,c),(b,d) in product(singles[0].items(),singles[1].items()):
                out[a+b] += c*d
                out[b+a] -= c*d
        else:
            out = Counter()
            for (a,c),(b,d),(r,s) in product(*(x.items() for x in singles)):
                out[a+b+r] += c*d*s
                out[a+r+b] -= c*d*s
        return out
    answers = Counter()
    for word,c in expand(0,None).items():
        parts = [word]
        # Four disjoint occupied traces need three genuine cuts.
        for chord in g.cotree():
            for k,w in enumerate(parts):
                if w.count(chord)==2:
                    i,j = (t for t,x in enumerate(w) if x==chord)
                    del parts[k]
                    parts.extend([w[j+1:]+w[:i],w[i+1:j]])
                    break
        if sorted(map(len,parts)) != [2,2,2,4]:
            continue
        pairs = tuple(sorted(tuple(sorted(x-16 for x in w)) for w in parts if len(w)==2))
        word, = (w for w in parts if len(w)==4)
        start = word.index(min(word))
        box = tuple(x-16 for x in word[start:]+word[:start])
        answers[pairs,box] += c*wick
    return outputs,answers


def units(cycle):
    return [(cycle[i],cycle[(i+1)%len(cycle)]) for i in range(len(cycle))]


def trace(product_word):
    return int(all(x[1]==y[0] for x,y in zip(product_word,product_word[1:]+product_word[:1])))


def color(rows):
    """Explicit assignments in the occupied traces of the four remaining matrix units."""
    matrices = units([4,5,6,7])
    orders = [p for p in permutations(range(4)) if trace([matrices[i] for i in p])]
    assert len(orders)==4
    masks = defaultdict(Counter)
    for (pairs,box),c in rows.items():
        if not c:
            continue
        rest = tuple(sorted(box))
        for bits in product((0,1),repeat=3):
            raw = tuple(s[x] for s,x in zip(pairs,bits))
            other = tuple(s[1-x] for s,x in zip(pairs,bits))
            chosen = tuple(sorted(raw)),tuple(sorted(other))
            t = 0
            for p in permutations(range(3)):
                placement = tuple(raw[j] for j in p)+tuple(other[j] for j in p)
                for order in orders:
                    perm = tuple(box[order.index(j)] for j in range(4))
                    t += permutation_sign(placement+perm)*permutation_sign(perm)
            masks[rest][chosen] += t*c
    return masks


def direct(row,aut):
    graph = Graph(14,row['edges'])
    output,words = trace_words(graph.edges)
    mask = color(words)
    cycles = graph.cycle_matrix()
    columns = {}
    for chain in series_chains(graph):
        for k,v in enumerate(chain.vertices[1:-1]):
            columns[output.index(v)] = tuple(c[chain.edges[k]]*chain.signs[k] for c in cycles)
    minor = {p:int(fmpz_mat([columns[i] for i in p]).det()) for p in combinations(range(10),3)}
    units = [tuple(int(i==j) for j in range(5)) for i in range(5)]
    results = [Fraction(),Fraction()]
    nonzero = 0
    for rest,counts in mask.items():
        groups = []
        for (a,b),v in counts.items():
            factor = minor[a]*minor[b]*permutation_sign(a+b+rest)
            if factor and v:
                groups.append((a,b,factor,v))
        weight = sum(d*c for a,b,d,c in groups)
        if not weight:
            continue
        a,b,orientation,_ = groups[-1]
        points = iter([*units[2:],(-3,-3,-1,-1,-1)])
        momenta = {v:units[0] if i in a else units[1] if i in b else next(points)
                   for i,v in enumerate(output)}
        values = integrate(ThreeLoopPolynomial(graph,momenta,H=5,T=0,check=False))
        for i,k in enumerate(values):
            results[i] += Fraction(weight,orientation*aut)*k
        nonzero += 1
    return list(map(str,results)),nonzero


if __name__=='__main__':
    data = json.loads((HERE/'detector.json').read_text())
    records = [r for line in (HERE.parent/'rooted.jsonl').read_text().splitlines()
               if (r:=json.loads(line))['family']=='bulk3_5']
    n = 0
    for row,expected in zip(records,data['graphs'],strict=True):
        result,count = direct(row,expected['aut'])
        assert row['index']==expected['index'] and result==expected['value'] and count==expected['groups'],(row['index'],result,expected,count)
        n += count
    print(len(records),'graphs',n,'five-coordinate integrals')

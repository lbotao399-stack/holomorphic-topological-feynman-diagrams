"""Independent rational checks on the 22 exceptional six-loop density spaces."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from pathlib import Path
from random import Random
import sys
import json

from flint import fmpq_mat as Mat, fmpq as Q

ORDER = Path(__file__).resolve().parents[2]/'explore/five-d-cs-costello/order-six'
FOLDER = ORDER/'color-spans'
sys.path.insert(0, str(ORDER/'k4'))
import original


def kernel(a):
    # Each row returned is a right-null vector.
    reduced, rank = a.rref()
    pivots = [next(j for j in range(a.ncols()) if reduced[i,j]) for i in range(rank)]
    vectors = []
    for k in range(a.ncols()):
        if k not in pivots:
            x = [int(j==k) for j in range(a.ncols())]
            for i, j in enumerate(pivots):
                x[j] = -reduced[i,k]
            vectors.append(x)
    return vectors


def regions(edges):
    # Start with deleted edge sets. Keep only minimal separating sets with the
    # required number of terminals and a nonempty space of internal cycles.
    for n in (2, 3):
        for cut in combinations(range(19), n):
            part = [{i} for i in range(14)]
            for j, (x,y) in enumerate(edges):
                if j not in cut and part[x] != part[y]:
                    block = part[x] | part[y]
                    for v in block:
                        part[v] = block
            blocks = set(map(frozenset,part))
            if len(blocks)!=2 or not all(part[edges[j][0]] != part[edges[j][1]] for j in cut):
                continue
            for region in blocks:
                marks = frozenset(v-10 for v in region if v>=10)
                if len(marks)+n != 4:
                    continue
                inner = [j for j,(x,y) in enumerate(edges) if {x,y}<=region]
                h = len(inner) - len(region) + 1
                if h>0:
                    assert len(inner)==3*h+1
                    yield h, marks, cut, frozenset(inner)


def grounded(edges, t, selected):
    # Ground vertex zero and solve directly for node potentials.
    incidence = [[int(a==v)-int(b==v) for a,b in edges] for v in range(1,14)]
    weighted = Mat([[Q(x,w) for x,w in zip(row,t)] for row in incidence])
    currents = weighted.transpose()*(Mat(incidence)*weighted.transpose()).inv()
    charges = [[0,0] for _ in range(13)]
    others = sorted(set(range(4))-set(selected))
    if len(selected)==1:
        tests = [(0,0),(1,-1),(2,3),(-3,-2)]
    else:
        tests = [(1,-1),(3,-3),(2,3),(-6,1)]
    for j,p in zip(list(selected)+others, tests):
        charges[j+9] = p
    y = currents*Mat(charges)
    assert Mat(incidence)*y == Mat(charges)
    cycles = kernel(Mat(incidence))
    h = Mat([[row[j]*y[j,d] for j in range(19)] for row in cycles for d in range(2)])
    k = kernel(h)
    assert len(k)==7
    return incidence,y,k


def check_flag(edges, t, cuts, selected, record, idx):
    incidence,y,k = grounded(edges,t,selected)
    levels = []
    for h,marks,cut,inside in cuts:
        if not set(selected)<=marks:
            continue
        if Mat([[y[e,0],y[e,1]] for e in cut]).rank()==2:
            levels.append((h,inside))
    levels.sort()
    levels.append((6,frozenset(range(19))))
    assert [h for h,_ in levels]==record['cycle_dimensions'][idx]
    marked = {10+j for j in selected}
    incident = {j for j,e in enumerate(edges) if not marked.isdisjoint(e)}
    vertical = incident<=levels[0][1] and len(incident)==len(selected)+1
    assert vertical==record['vertical'][idx]

    # Compute each new orthogonal block from its support and all preceding
    # cycles. Test the entire derivative image on the seven rational tangents.
    old = []
    last = frozenset()
    pairs = 0
    ranks = []
    for h,inside in levels:
        assert last<inside
        equations = incidence+[[int(i==j) for j in range(19)]
                               for i in range(19) if i not in inside]
        equations += [[u*v for u,v in zip(t,c)] for c in old]
        basis = kernel(Mat(equations))
        b = h-len(old)
        assert len(basis)==b
        def image(r,s):
            return [sum(u*v*w for u,v,w in zip(r,s,z)) for z in k]
        for row in basis:
            for prev in old:
                assert not any(image(row,prev))
        rank = Mat([image(x,y) for x in basis for y in basis]).rank()
        allowance = b+int(not old and not vertical)
        assert 0<rank<=allowance
        ranks.append(rank)
        pairs += min(b//2,(allowance-1)//2)
        old.extend(basis)
        last = inside
    assert record['orders'][idx]==3-pairs
    return ranks


MONS = [(a,b,6-a-b) for a in range(7) for b in range(7-a)]


def jet(x, r):
    # Coefficients of the full degree-six polynomial translated to x.
    return [prod(comb(a,b)*(v**(a-b) if a>=b else 0)
                 for a,b,v in zip(exp,r,x,strict=True)) for exp in MONS]


def upper(record):
    tests = []
    e,f,*singles = record['orders']
    for t in range(7):
        tests.extend(jet((0,1,t),(k,0,0)) for k in range(e))
        tests.extend(jet((1,-t,t),(0,k,0)) for k in range(f))
    for point, n in zip([(0,0,1),(0,1,0),(1,0,0),(1,-1,1)], singles):
        tests.extend(jet(point,(i,j,k))
                     for i in range(n) for j in range(n-i) for k in range(n-i-j))
    basis = Mat(kernel(Mat(tests)))
    def evaluate(p):
        u,v,w,_ = [original.P[p[j]] for j in record['slots']]
        def det(a,b):
            return a[0]*b[1]-a[1]*b[0]
        return jet((det(u,v),det(u,w),det(v,w)),(0,0,0))
    values = Mat([evaluate(p) for p in record['placements']])*basis.transpose()
    ranked = Mat(record['echelon'])
    rank = values.rank()
    assert rank==ranked.rank()==len(record['pivots'])
    assert ranked.transpose()*Mat([values.tolist()[j] for j in record['pivots']])==values
    return values.transpose()



def original_values(edges, index, record, rank):
    # Direct signed densities as exact rational numbers, changing the
    # omitted differential and the integer resistance chart at each sample.
    rng = Random(161803+index)
    samples = []
    digest = sha256()
    for j in range(rank):
        t = list(map(Fraction, rng.sample(range(1,42),19)))
        values = [original.density(edges,t,[original.P[i] for i in p],omit=j)
                  for p in record['placements']]
        assert len(set(u for _,u in values))==1
        samples.append([Q(str(x)) for x,_ in values])
        digest.update((str(values)+'\n').encode())
    dense = Mat(samples)
    assert dense.rank()==rank
    pivots = Mat([[row[j] for j in record['pivots']] for row in samples])
    assert pivots*Mat(record['echelon'])==dense
    return dense,digest.hexdigest()


def sparse(dense, record, rows):
    weights = []
    for p in record['placements']:
        channel = ['0']*4
        for j,x in rows.pop(tuple(p)):
            channel[j//2] = x
        weights.append(channel)
    assert not rows
    rhs = dense*Mat(weights)
    support = record['retained']
    columns = dense.transpose().tolist()
    rejected = 0
    for size in range(len(support)):
        for ids in combinations(range(dense.ncols()),size):
            joined = Mat([columns[j] for j in ids]+rhs.transpose().tolist())
            assert joined.rank()>size
            rejected += 1
    reduced = Mat([columns[j] for j in support]).transpose()
    result = (reduced.transpose()*reduced).inv()*reduced.transpose()*rhs
    assert reduced*result==rhs
    for j,vals in zip(support,result.tolist(),strict=True):
        terms = [[2*k,str(x)] for k,x in enumerate(vals) if x]
        assert terms
        rows[tuple(record['placements'][j])] = terms
    return rejected


def check(stream):
    receipt = json.loads((FOLDER/'flags.json').read_text())
    old = json.loads((FOLDER/'counts.json').read_text())
    data = stream.read_bytes()
    assert sha256(data).hexdigest()==receipt['input_sha256']==old['output_sha256']
    rows = defaultdict(dict)
    for line in data.splitlines():
        i,p,terms = json.loads(line)
        rows[i][tuple(p)] = terms
    assert set(receipt['graphs'])==set(old['uncolored_upper_minus_lower'])
    details = {}
    totals = Counter()
    for index,record in receipt['graphs'].items():
        i = int(index)
        edges = [(a,b) for path in original.GRAPHS[i]['chains'] for a,b in zip(path,path[1:])]
        cuts = list(regions(edges))
        t = Random(20261213+i).sample(range(1,38),19)
        p = record['slots']
        tests = [p[:2], p[2:]]+[[j] for j in p]
        block_ranks = [check_flag(edges,t,cuts,mk,record,j) for j,mk in enumerate(tests)]
        predictions = upper(record)
        rank = predictions.rank()
        n = len(rows[i])
        assert n-rank==old['uncolored_upper_minus_lower'][index]
        actual, digest = original_values(edges,i,record,rank)
        assert Mat(predictions.tolist()+actual.tolist()).rank()==rank
        failed = sparse(actual,record,rows[i])
        totals.update(dict(graphs=1,flags=len(tests),blocks=sum(map(len,block_ranks)),
                           original_densities=n*rank, independent_relations=n-rank,
                           exact_relation_checks=(n-rank)*rank,
                           smaller_supports_rejected=failed, requests_removed=n-len(rows[i])))
        details[index] = dict(metric_image_dimensions=block_ranks, rank=rank,
                              retained=len(rows[i]), original_values_sha256=digest)
    digest = sha256()
    counts = Counter()
    for i,slots in rows.items():
        counts['graphs'] += 1
        for p,terms in slots.items():
            digest.update((json.dumps([i,p,terms],separators=(',',':'))+'\n').encode())
            counts['densities'] += 1
            counts['coefficients'] += len(terms)
    assert counts==receipt['counts'] and digest.hexdigest()==receipt['output_sha256']
    return dict(tests=dict(totals), final_stream=dict(counts),
                sha256=digest.hexdigest(), graphs=details)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stream', type=Path)
    print(json.dumps(check(parser.parse_args().stream), indent=2))

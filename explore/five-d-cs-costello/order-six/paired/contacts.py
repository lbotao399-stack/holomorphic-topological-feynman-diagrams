"""Direct paired weights for all rank channels, with signed cut and bubble checks."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'planar'))
import detector as det
from detector import BASE,P,G,PERMS,GRAPHS,COLORS,source,key,transport,evaluate,load
import reduce

RANKS=(0,2,4,6)
MODES=(1,2,3)
MIXED={int(i):r for i,r in load('six-core/two.json').items()}


def compact(v):
    return {k:t for k,t in v.items() if t}


def tables():
    gathered={}
    def add(i,order,rows,reference=None):
        i=int(i)
        assert i not in gathered
        assert sorted(order)==list(G)
        if reference is not None:
            for w in PERMS:
                a=evaluate(order,rows,[det.ORD[j] for j in w])
                b=list(map(Q,reference[''.join(map(str,w))]))
                assert a==b+[0]*(3-len(b)),(i,w,a,b)
        gathered[i]=order,rows
    for row in load('ladders/values.json')['graphs']:
        add(row['graph'],G,[[3,0,-Q(row['geometric_multiplier'])]])
    for f in ('k4/kernels','six-core/single','six-core/single_mixed'):
        for i,r in load(f+'.json').items():
            add(i,G,r['polynomial'],r['values'])
    scalar=load('diamonds/scalar.json')
    right=load('diamonds/right.json')
    for i in range(418,422):
        if i==418:
            rows=[[3,0,*[-Q(t) for t in scalar['geometric_pi_3_5_7']]]]
            archive=scalar
        else:
            a,b,c,d=right['details'][str(i)]['polynomial']
            rows=[[4,0,*a],[3,0,*b],[3,1,*c],[2,2,*d],[2,1,*d]]
            archive=right
        for j,factor in [(i,Q(1)),(i+4,-Q(2,3))]:
            add(j,G,[[a,b,*[factor*Q(v) for v in col]] for a,b,*col in rows],
                archive['original_geometric'][str(j)])
    for name in ('parallel','cuts','repeated'):
        archive=load('links/'+name+'.json')
        for i,r in archive['details'].items():
            add(i,r['source_order'],r['polynomial'],archive['original_geometric'][i])
    assert len(gathered)==179
    return gathered


def geometric():
    values={}
    for i,(order,rows) in tables().items():
        for k in MODES:
            values[i,k]=tuple(evaluate(order,rows,[P[j] for j in source(k)]))
    for base,mixed in MIXED.items():
        for i in range(base,base+3):
            for k in MODES:
                p=[P[j] for j in source(k)]
                powers=[evaluate(G,[[a,b,1]],p)[0] for a,b in mixed['basis']]
                values[i,k]=tuple(sum(v*Q(t) for v,t in zip(powers,row[1+i-base],strict=True))
                                  for row in mixed['rows'])
    for (i,k),vec in values.items():
        for perm,sgn in reduce.actions(i):
            assert all(x==sgn*y for x,y in zip(vec,values[i,transport(k,perm)]))
        target,swaps=reduce.moves(i)
        if swaps:
            alt=reduce.expand(source(k),swaps)
            assert all(x==sum(c*values[target,key(w)][j] for w,c in alt) for j,x in enumerate(vec))
    assert len(values)==3*188
    return values


@cache
def cuts(i):
    edges=[e for chain in GRAPHS[i]['chains'] for e in zip(chain,chain[1:])]
    chords,cycles=reduce.old.cycle_basis(edges)
    groups=defaultdict(list)
    for j,col in enumerate(zip(*cycles)):
        assert any(col)
        groups[min(col,tuple(-x for x in col))].append(j)
    bad=set()
    for group in groups.values():
        for a,b in combinations(group,2):
            vertices={0}
            while True:
                n=len(vertices)
                for e,(u,v) in enumerate(edges):
                    if e not in (a,b) and (u in vertices or v in vertices):
                        vertices.update((u,v))
                if len(vertices)==n:
                    break
            assert len(vertices)<14
            slots=sorted(x-10 for x in vertices if x>=10)
            assert 1<=len(slots)<=3
            if len(slots)==2:
                bad.add(sum(slots) if slots[0]==0 else 6-sum(slots))
    return bad


def canonical(i,k):
    if k in cuts(i):
        return None,0
    data=defaultdict(set)
    for perm,sgn in reduce.actions(i):
        data[transport(k,perm)].add(sgn)
    j=min(data)
    if len(data[j])>1:
        return None,0
    return j,next(iter(data[j]))


def add(counter,terms,factor):
    for j,c in terms.items():
        counter[j]+=factor*c


def vectors(i):
    m=defaultdict(Counter)
    for r in COLORS[i]['bare']:
        if len(r['trace'])==1:
            a,b,c,d=r['trace'][0]
            assert a==0
            if b<d:
                m[c]=Counter(dict(r['rank_coefficients']))
    rows=defaultdict(Counter)
    for w in PERMS:
        rows[key(w)].update(reduce.old.weight(w,COLORS[i]['bare']))
    for k,a,b in ((1,2,3),(2,3,1),(3,1,2)):
        assert all(rows[k][r]==4*(m[a][r]-m[b][r]) for r in RANKS)
    for k in MODES:
        for perm,sgn in reduce.actions(i):
            assert all(rows[transport(k,perm)][r]==sgn*rows[k][r] for r in RANKS)
    return {k:compact(v) for k,v in rows.items() if any(v.values())}


def collapse(values):
    direct=defaultdict(Counter)
    reduced=defaultdict(Counter)
    sizes=Counter()
    for i,g in enumerate(GRAPHS):
        raw=vectors(i)
        target,swaps=reduce.moves(i)
        assert ((i,1) in values)==((target,1) in values)
        sizes['initial']+=len(raw)
        for k,terms in raw.items():
            factor=Q(1,2*g['aut'])
            add(direct[i,k],terms,factor)
            for w,x in reduce.expand(source(k),swaps):
                add(reduced[target,key(w)],terms,factor*x)
    merged={p:compact(v) for p,v in reduced.items() if any(v.values())}
    sizes['exchanged']=len(merged)
    final=defaultdict(Counter)
    for (i,k),terms in merged.items():
        j,sgn=canonical(i,k)
        if sgn:
            add(final[i,j],terms,sgn)
        else:
            sizes['null']+=1
            if (i,k) in values:
                assert not any(values[i,k])
    retained={p:compact(v) for p,v in final.items() if any(v.values())}
    sizes['signed']=len(retained)
    return direct,retained,dict(sizes)


def solved_totals(values,weights):
    result=defaultdict(Counter)
    for (i,k),rows in weights.items():
        if (i,k) not in values:
            continue
        base=next((b for b in MIXED if b<=i<=b+2),0)
        for j,v in enumerate(values[i,k]):
            if v:
                for rank,f in rows.items():
                    result[base][rank,j]+=v*f
    return {base:compact(z) for base,z in result.items()}


def row_data(terms):
    return [[r,str(terms[r])] for r in RANKS if terms.get(r)]


def run(out=None):
    values=geometric()
    direct,retained,sizes=collapse(values)
    totals=solved_totals(values,direct)
    assert totals==solved_totals(values,retained)
    tables={r:[totals[0].get((r,j),Q()) for j in range(3)] for r in RANKS}
    mixed={}
    for base in MIXED:
        rows=[]
        for j,(powers,*_) in enumerate(MIXED[base]['rows']):
            weights=row_data({r:totals[base].get((r,j),Q()) for r in RANKS})
            if weights:
                rows.append([powers,weights])
        mixed[base]=rows
    leading=load('planar/detector.json')
    assert tables[6]==list(map(sum,zip(*(map(Q,row) for row in leading['solved_bare'].values()))))
    assert [[a,dict(w)[6]] for a,w in mixed[383] if 6 in dict(w)]==leading['mixed']['rows']
    assert all(6 not in dict(w) for b in [59,286] for a,w in mixed[b])
    residual=[[i,list(source(k)),row_data(w)] for (i,k),w in sorted(retained.items()) if (i,k) not in values]
    assert [[i,p,dict(w)[6]] for i,p,w in residual if 6 in dict(w)]==leading['residual']
    buf=''.join(json.dumps(r,separators=(',',':'))+'\n' for r in residual)
    if out is not None:
        out.write_text(buf)
    else:
        assert buf==(HERE/"pending.jsonl").read_text()
    counts={r:sum(r in dict(w) for i,p,w in residual) for r in RANKS}
    return dict(stages=sizes,ordinary_graphs=len({i for i,p,w in residual}),ordinary_modes=len(residual),
                ordinary_by_rank=counts,ordinary_sha256=sha256(buf.encode()).hexdigest(),
                solved_bare={r:list(map(str,v)) for r,v in tables.items()},mixed=mixed,
                mixed_modes=[[i,list(source(k)),row_data(w)] for (i,k),w in sorted(retained.items())
                             if i in MIXED])


if __name__=='__main__':
    print(json.dumps(run(HERE/'pending.jsonl' if '--write' in sys.argv else None),indent=2))

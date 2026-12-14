"""Exact triangulation and half-open cone enumeration for the two odd arms."""
from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import comb
from pathlib import Path
from flint import fmpz_mat

ROOT=Path(__file__).resolve().parents[2]
source=ROOT/"explore/five-d-cs-costello/order-six/six-core/two.json"
counts=ROOT/"explore/circuit-general/rational-pole-closure/mixed.json"


def vertices(edges):
    out=[]
    for idx in combinations(range(9),4):
        seen={edges[0][0]}
        for turn in range(5):
            for i,(a,b) in enumerate(edges):
                if i not in idx and (a in seen or b in seen):
                    seen.update((a,b))
        if len(seen)==6:
            out.append(tuple(int(i in idx) for i in range(9)))
    return out


def simplices(V):
    # Expose the faces by every proper coordinate sum.
    faces=set()
    full=(1<<len(V))-1
    for m in range(1,511):
        values=[sum(a for i,a in enumerate(v) if (m>>i)&1) for v in V]
        best=min(values)
        f=sum(1<<i for i,h in enumerate(values) if h==best)
        if f!=full:
            faces.add(f)

    @cache
    def pull(f):
        first=f&-f
        i=first.bit_length()-1
        if f==first:
            return ((i,),)
        proper={f&g for g in faces if f&g and not g&first}
        facets=[]
        for g in sorted(proper,key=lambda a:(-a.bit_count(),a)):
            if not any(g&h==g for h in facets):
                facets.append(g)
        return tuple((i,)+s for h in facets for s in pull(h))

    cells=pull(full)
    assert len(set(cells))==len(cells) and all(len(s)==9 for s in cells)
    return cells


def classes(inv,d):
    zero=(0,)*9
    if d==1:
        return [zero]
    group={zero}
    queue=[zero]
    cols=list(zip(*inv))
    for x in queue:
        for c in cols:
            y=tuple((u+v)%d for u,v in zip(x,c))
            if y not in group:
                group.add(y)
                queue.append(y)
    assert len(group)==d
    return queue


def count(edges):
    V=vertices(edges)
    cells=simplices(V)
    rays=[(1,)+v[:-1] for v in V]
    # Direction minus an interior point. Each coefficient is strictly negative.
    delta=[-sum(7**i*v[j] for i,v in enumerate(rays)) for j in range(9)]
    dets=Counter()
    levels=Counter()
    opens=Counter()
    for cell in cells:
        matrix=fmpz_mat([rays[i] for i in cell]).transpose()
        d=abs(int(matrix.det()))
        assert d>0
        dets[d]+=1
        inverse=matrix.inv()*d
        inv=[[int(i) for i in row] for row in inverse.tolist()]
        assert fmpz_mat(inv)*matrix==fmpz_mat([[d*int(i==j) for j in range(9)] for i in range(9)])
        sides=[sum(a*b for a,b in zip(r,delta)) for r in inv]
        assert all(sides)
        opens[sum(s<0 for s in sides)]+=1
        # (q,a_0,...,a_7) is shifted by (1,1,1,0,...,0)/2.
        origin=[sum(row[:3]) for row in inv]
        for g in classes(inv,d):
            coeff=[(v+2*y)%(2*d) for v,y in zip(origin,g)]
            lam=[2*d if t==0 and s<0 else t for s,t in zip(sides,coeff)]
            level=sum(lam)
            assert level%(2*d)==d and d<=level<=17*d
            levels[level//(2*d)]+=1
    box=[levels[i] for i in range(9)]
    low=[sum(comb(8+j-k,8)*box[k] for k in range(j+1)) for j in range(9)]
    return dict(vertices=len(V),cells=len(cells),volume=sum(box),determinants=dict(sorted(dets.items())),
                open_facets=dict(sorted(opens.items())),box=box,low=low)


if __name__=="__main__":
    exact=json.loads(source.read_text())
    results={i:count(z['edges']) for i,z in exact.items()}
    direct=json.loads(counts.read_text())
    for i,row in results.items():
        assert row['low']==direct[i]['low'] and row['box']==direct[i]['box']
    print(json.dumps(results,indent=2))

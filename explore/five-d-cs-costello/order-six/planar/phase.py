"""Top single-trace coefficients and the conservation identity at six loops."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import factorial
from pathlib import Path
import json

BASE=Path(__file__).resolve().parents[1]


def load(f):
    return json.loads((BASE/f).read_text())


def sign(v):
    return (-1)**sum(x>y for i,x in enumerate(v) for y in v[i+1:])


@cache
def embeddings(core):
    slots=[[] for _ in range(10)]
    for i,(u,v) in enumerate(core):
        slots[u].append(2*i)
        slots[v].append(2*i+1)
    out=[]
    for mask in range(1<<10):
        move=[-1]*30
        for v,(a,b,c) in enumerate(slots):
            if mask>>v & 1:
                b,c=c,b
            move[a^1],move[b^1],move[c^1]=b,c,a
        faces=[]
        for h in range(30):
            if move[h]<0:
                continue
            face=[]
            while move[h]>=0:
                face.append(h)
                move[h],h=-1,move[h]
            faces.append(face)
        if len(faces)==7:
            for face in faces:
                assert len({e//2 for e in face})==len(face)
                out.append((mask,face))
    return out


def fluxes(edges):
    # Complete the network with four incoming spokes from vertex 14.
    # Give the nine chords independent currents and impose conservation.
    from flint import fmpz_mat
    full=[(14,v) for v in range(10,14)]+edges
    B=fmpz_mat([[int(y==v)-int(x==v) for x,y in full] for v in range(14)])
    r,den,rank=B.rref()
    assert rank==14
    pivots=[next(j for j in range(23) if r[i,j]) for i in range(rank)]
    free=[j for j in range(23) if j not in pivots]
    flow=[[int(i==j) for j in free] for i in range(23)]
    for k,i in enumerate(pivots):
        flow[i]=[-int(r[k,j])//int(den) for j in free]
    assert B*fmpz_mat(flow)==fmpz_mat(14,9)
    return flow[:4]+[w for f in flow[4:] for w in ([-z for z in f],f)]


def verify_phase(slots,mask,word,flows):
    local=[]
    for i,(a,b,c) in enumerate(slots):
        local.append((a,c if mask>>i & 1 else b))
    for i,j in combinations(range(9),2):
        def area(u,v):
            return flows[u][i]*flows[v][j]-flows[u][j]*flows[v][i]
        assert sum(area(a,b) for a,b in local)==sum(area(a,b) for a,b in combinations(word,2))


def audit():
    graphs=load('census/graphs_10.json')
    colors=load('census/six_loop_colors.json')
    assert len(graphs)==len(colors)==4420
    count=0
    kept=[]
    for i,(g,c) in enumerate(zip(graphs,colors)):
        ch=g['chains']
        emb=embeddings(tuple((s[0],s[-1]) for s in ch))
        expected={tuple(t['trace'][0]):dict(t['rank_coefficients'])[6] for t in c['bare']
                  if 6 in dict(t['rank_coefficients'])}
        marked={j for j,s in enumerate(ch) if len(s)>2}
        found=Counter()
        for rotation,face in emb:
            if not marked.issubset({h//2 for h in face}):
                continue
            edges=[e for s in ch for e in zip(s,s[1:])]
            slots=[[] for _ in range(10)]+[[j] for j in range(4)]
            for j,(a,b) in enumerate(edges):
                slots[a].append(4+2*j)
                slots[b].append(5+2*j)
            ids=[]
            mask=rotation
            for h in face:
                path=ch[h//2]
                if h&1:
                    path=path[::-1]
                for v in path[1:-1]:
                    ids.append(v-10)
                    # Entering a bivalent through the first half-edge
                    # requires the reverse cyclic order for the mark.
                    mask|=(1-(h&1))<<v
            word=tuple(ids[ids.index(0):]+ids[:ids.index(0)])
            assert sorted(word)==list(range(4))
            found[word]+=sign(sum(slots,[]))*(-1)**mask.bit_count()
            verify_phase(slots,mask,word,fluxes(edges))
            count+=1
        assert {k:v for k,v in found.items() if v}==expected
        if expected:
            kept.append(i)
    assert len(kept)==68
    return dict(planar_graphs=kept,ribbon_tests=count,independent_flow_wedges=36*count)


def relation():
    # tanh(b z)/b, with b squared = -1/4.
    a=[]
    for i in range(6):
        val=Q((-1)**i,4**i*factorial(2*i+1))
        a.append(val-sum(q*Q((-1)**(i-j),4**(i-j)*factorial(2*i-2*j)) for j,q in enumerate(a)))
    k2=-Q(3,20)
    k3=-Q(1,15)
    k4=[Q(4216,212625),-Q(130727,92897280)]
    k5=[Q(53281,3402000),-Q(130727,92897280)]
    assert k3==k2+a[1]
    assert k5==[k4[0]+a[1]*k2+a[2],k4[1]]
    offset=[a[1]*k4[0]+a[2]*k2+a[3],a[1]*k4[1]]
    return dict(tanh_over_b=list(map(str,a)),k7_minus_k6=list(map(str,offset)))


if __name__=='__main__':
    print(json.dumps(dict(**audit(),**relation()),indent=2))

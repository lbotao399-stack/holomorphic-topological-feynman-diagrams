"""Unspecialized density and flag contractions for two soft four-loop charts."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import prod
from pathlib import Path
import json, sys

HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/"explore/five-d-cs-costello/order-six/cartan"
sys.path.insert(0,str(SRC))
import four
q=four.q


def sign(a):
    return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])


def tensor(red):
    # Vertex rotations and edge transpositions determine color index loops.
    edges=[e for c in red.chains for e in zip(c,c[1:])]
    slots=[[] for _ in range(6)]+[[k] for k in range(4)]
    for k,(a,b) in enumerate(edges):
        slots[a].append(4+2*k)
        slots[b].append(5+2*k)
    orientation=sign(sum(slots,[]))
    result=defaultdict(Counter)
    for rev in range(1<<10):
        nxt=[None]*30
        for i,f in enumerate(slots):
            a,b,c=f
            if rev>>i&1:
                b,c=c,b
            nxt[a],nxt[b],nxt[c]=b,c,a
        for cut in [-1]+list(range(13)):
            seen=set()
            empty=0
            external=[]
            for h in range(30):
                if h in seen:
                    continue
                k=h
                word=[]
                while k not in seen:
                    seen.add(k)
                    if k<4:
                        word.append(k)
                    k=nxt[k]
                    if k>=4 and (k-4)//2!=cut:
                        k^=1
                assert k==h
                if word:
                    external.append(tuple(word))
                else:
                    empty+=1
            if any(len(w)==1 for w in external):
                continue
            trace=tuple(external)
            scale=orientation*(-1)**rev.bit_count()
            if cut<0:
                result[(trace,empty)][()]+=scale
                for i in range(10):
                    result[(trace,empty)][i,]+=scale*(-1)**(rev>>i&1)
                for i,j in q.PAIRS:
                    result[(trace,empty)][i,j]+=scale*(-1)**((rev>>i&1)+(rev>>j&1))
            else:
                # A scalar edge has zero contribution at a commutator endpoint.
                i,j=sorted(edges[cut])
                result[(trace,empty-1)][i,j]-=scale*(-1)**((rev>>i&1)+(rev>>j&1))
    return result


def multiply(x,y):
    out=Counter()
    for (a,b),c in x.items():
        for (d,e),f in y.items():
            if b==d:
                out[a,e]+=c*f
    return out


def test_color(trace,order,kind):
    H={(1,1):1,(4,4):-1}
    fields=[H,{(1,2):1},{(2,3):1},{(3,1):1}] if kind=="cyclic" else [
            H,{k:F(c,2) for k,c in H.items()},{(2,3):1},{(3,2):1}]
    c=1
    for first,*rest in trace:
        x=fields[order[first]]
        for j in rest:
            x=multiply(x,fields[order[j]])
        c*=sum(z for (i,j),z in x.items() if i==j)
    return c


def channel(m):
    return "bare" if not m else "one" if len(m)==1 else "square" if m[0]==m[1] else "pair"


def full(red,order,kind,step,balance):
    P=[[0,0],[1,0],[0,1],[-1,-1]]
    slot=int(kind=="double")
    P[0][slot]+=step*(-1)**slot
    P[balance][slot]-=step*(-1)**slot
    src=[P[i] for i in order]
    density,factor,U=four.unintegrated_density(red,q.POINT,src)
    marks,U2=q.mark_polynomials(red,src,q.POINT)
    assert U==U2
    scale=F(U)**7*factor*q.SCALE/prod(q.POINT[e] for e,j,k in red.interior)
    marked={():density}
    marked.update({(i,):x*density for i,x in enumerate(marks)})
    marked.update({(i,j):marked[i,]*marks[j] for i,j in q.PAIRS})
    return {m:intval(red.integrate_polynomial(y)*scale) for m,y in marked.items()}


def intval(x):
    assert x.denominator==1
    return int(x)


def audit(index):
    red=q.Reduction(q.graphs[index])
    expected=Counter()
    checks=0
    for H,u,forms in four.modes(index,red):
        for (key,_),x in zip(forms,four.reference(red,H,u,forms),strict=True):
            expected[key]+=x
            checks+=1
    colors=tensor(red)
    actual=Counter()
    nonzero=0
    for n,order in enumerate(permutations(range(4))):
        for kind in ("cyclic","double"):
            weights=defaultdict(Counter)
            for (trace,rank),entries in colors.items():
                color=test_color(trace,order,kind)
                for m,z in entries.items():
                    if color*z:
                        weights[kind,channel(m),rank][m]+=color*z
            assert weights
            def eval_at(step):
                return full(red,order,kind,step,1+n%3)
            # Minus derivative. The sign is applied after the raw diagram.
            diff=Counter()
            for j,a in [(1,-45),(2,9),(3,-1)]:
                pos,neg=eval_at(j),eval_at(-j)
                for m in pos:
                    diff[m]+=a*(pos[m]-neg[m])
            assert all(x%60==0 for x in diff.values())
            assert all(not x for m,x in diff.items() if 6+order.index(0) in m)
            for key,row in weights.items():
                val=F(sum(a*diff[m] for m,a in row.items())*sign(order),60)
                actual[key]+=intval(val)
                nonzero+=bool(val)
    assert actual==expected,(index,actual,expected)
    return dict(graph=index,checks=checks,balanced=288,nonzero=nonzero,results=[[*k,str(v)] for k,v in sorted(actual.items())])


if __name__=="__main__":
    q.POINT=(3,8,5,7,11,13,17,1,19)
    print(json.dumps(dict(point=q.POINT,charts=[audit(i) for i in (3,39)]),indent=2))

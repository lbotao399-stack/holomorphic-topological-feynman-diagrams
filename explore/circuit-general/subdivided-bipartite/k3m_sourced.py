"""Exact marked coefficient for a subdivided K3,m family at H=T=1.

All m−3 splits are on terminal-0 edges to distinct initial satellites.
Normalizations, oriented ordering and convergence proof: k3m_sourced.md.
The two returned channels multiply pi^(m−1) and pi^(m+1), respectively.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from math import factorial, comb
from pathlib import Path
import k3m_probe as P

def bump(key,i,j=1):
    return key[:i]+(key[i]+j,)+key[i+1:]

def nonzero(rows):
    return {key:value for key,value in rows.items() if value}

@lru_cache(maxsize=None)
def grouped_local(pattern,degree,extra):
    """Wick slots on a satellite; sum the identical source slots in O(degree)."""
    slots=tuple((kind,i) for i,kind in enumerate(pattern) if kind>=0)
    slots+=tuple((1,i) for i in extra)
    total=Counter()
    def rec(slots,powers,ell,coord,h,weight):
        if not slots:
            remaining=degree-h
            for u in range(remaining+1):
                v=remaining-u
                k=powers[0],powers[1]+u,powers[2]+v
                c=coord[:4]+(coord[4]+u,coord[5]+v)
                total[k,ell+remaining,c]+=weight/(factorial(u)*factorial(v))
            return
        (kind,i),tail=slots[0],slots[1:]
        for j in range(3):
            if j==i:
                continue
            q=bump(powers,j)
            if i:
                rec(tail,q,ell+1,bump(coord,2*kind+i-1),h,weight)
            if j:
                rec(tail,q,ell+1,bump(coord,2*kind+j-1),h,-weight)
        if kind==0:
            for pos,(other,j) in enumerate(tail):
                if other==0:
                    rec(tail[:pos]+tail[pos+1:],powers,ell+1,coord,h,weight/2)
        elif h<degree:
            rec(tail,powers,ell+1,coord,h+1,-weight)
    rec(slots,(0,0,0),0,(0,)*6,0,P.F(1))
    return nonzero(total)

@lru_cache(maxsize=None)
def leaf(degree,extra):
    """Sum the two forced-real leaf allocations before any star integrations."""
    bound=Counter()
    pending=Counter()
    terms=Counter()
    for pattern,sign in [((0,1,0),1),((0,0,1),-1)]:
        for (powers,ell,projection),weight in grouped_local(pattern,degree,extra).items():
            beta=tuple(P.F(3,2)+extra.count(i)+k-int(i==0) for i,k in enumerate(powers))
            q=P.F(3,2)+ell
            assert 0<min(beta) and max(beta)<q and sum(beta)>=q
            key=beta,q,projection
            if sum(beta)==q:
                bound[key]+=sign*weight
            pending[key]+=sign*weight
    assert not any(bound.values())
    for (beta,q,projection),weight in nonzero(pending).items():
        assert sum(beta)>q
        for side,value in P.star(beta,q).items():
            terms[side+projection]+=weight*value
    return nonzero(terms),len(bound)

def intermediate(m,degrees,marks):
    labels=(0,1,2,3,m,m+1,m+2)
    loc={v:i for i,v in enumerate(labels)}
    seed_degrees=tuple(degrees[v-1] for v in labels[1:])
    seed_marks=tuple((i,loc[j]) for i,j in marks if j in loc)
    # The topological determinant orientation is supplied separately below.
    out=P.base.contractions(seed_degrees,seed_marks)
    for j in range(4,m):
        extra=tuple(i for i,v in marks if v==j)
        factor,_=leaf(degrees[j-1],extra)
        out=P.base.mul(out,factor)
    return out

def branch_data(m,word):
    split=m-3
    weights={((),(0,)*split,(0,)*split):1}
    for e in word:
        i,j=e
        nxt=Counter()
        if i==0 and m+3<=j<m+3+split:
            j0=j-m-3; parent=(0,3+j0); affine=-1
        elif m+3<=i<m+3+split and j==i-m:
            j0=i-m-3; parent=(0,j); affine=1
        else:
            assert 0<=i<3 and 3<=j<m+3 and not (i==0 and j<3+split),e
            parent=e; affine=0
        for (w,a,b),co in weights.items():
            nxt[(tuple(sorted(w+(parent,))),a,b)]+=co
            if affine<0:
                nxt[w,bump(a,j0),b]-=co
            if affine>0:
                nxt[w,a,bump(b,j0)]+=co
        weights=nonzero(nxt)
    return weights

def select(m,alphas,mus,word):
    assert m>=4 and len(alphas)==m+2 and len(mus)==m-3
    assert all(type(x) is int and x>=0 for x in alphas+mus)
    assert sum(alphas)+sum(mus)==2*m-2+len(word),"homogeneity"
    total=Counter()
    for (marks,left,right),sign in branch_data(m,word).items():
        old=list(alphas)
        scalar=P.F(sign)
        for j,(power,a,b) in enumerate(zip(mus,left,right)):
            shifted=power-1-a-b
            if shifted<0:
                break
            old[j+2]+=shifted
            p=shifted+b; q=a
            scalar*=comb(old[j+2],shifted)*P.F(factorial(p)*factorial(q),factorial(p+q+1))
        else:
            for key,value in intermediate(m,tuple(old),marks).items():
                total[key]+=scalar*value
    out=nonzero(total)
    print("combined terminal integrand",m,len(out),flush=True)
    groups=P.derivative_groups(P.Proxy(out),(0,)*10)
    ordinary=P.reduced_moments(groups)
    raised=P.reduced_moments(groups,True)
    a=P.integrate_moments(ordinary)
    b=P.integrate_moments(raised)
    assert a==b
    sign=(-1)**((m-3)*(m-4)//2)
    return tuple(sign*x for x in a),(len(ordinary),len(raised))

def local_test():
    rows=0
    for pattern in [(-1,0,1),(0,1,0),(0,0,1)]:
        for extra in [(),(0,),(1,2),(2,2)]:
            for d in range(5):
                got=grouped_local(pattern,d,extra)
                old=P.base.marked_local(pattern,d,extra)
                assert got==old
                rows+=1
    print("grouped vs original labeled local expansion",rows,flush=True)
    assert [leaf(d,extra)[1] for d,extra in [
        (0,()),(1,()),(2,()),(2,(1,)),(3,(0,1)),(4,(2,2))]]==[0,1,2,1,1,2]
    seed=P.base.contractions((8,0,0,0,0,0),((1,4),(2,5)))
    narrowed=P.calc(5,"polynomial")
    assert P.base.mul(seed,leaf(0,())[0])==narrowed and len(narrowed)==21130
    print("K35 vs K34×leaf exact Laurent comparison passed",len(narrowed),flush=True)

def replay():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--cube-check",action="store_true")
    args=parser.parse_args()
    P.use_base(args.root)
    local_test()
    ans,n=select(5,(7,0,0,1,0,0,0),(1,1),((1,5),(2,6)))
    assert ans==(P.F(15687558427,4499774370000),-P.F(142105393,402265543680))
    print("forced-satellite source coefficient",*map(str,ans),n,flush=True)
    if args.cube_check:
        ans,n=select(4,(1,1,0,0,1,2),(1,),())
        assert ans==(P.F(391,6237),-P.F(527,83160))
        print("K34 known cube coefficient",*map(str,ans),n,flush=True)
        ans,n=select(4,(1,0,0,0,1,2),(3,),((0,7),))
        assert ans==(P.F(3757073,53071200),-P.F(697483,97297200))
        print("K34 original split-segment first-current cube coefficient",*map(str,ans),n,flush=True)
if __name__=="__main__":
    replay()

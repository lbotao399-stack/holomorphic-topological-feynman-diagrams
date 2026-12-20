"""Exact integrated source/word witnesses with split edges on distinct terminals.

Use with k3m_sourced.py, k3m_probe.py and k34_second.py. See k3m_mixed_notes.md.
"""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
from math import factorial,comb
from functools import lru_cache
import k3m_sourced as S

P=S.P

@lru_cache(maxsize=None)
def leaf(colour,degree,extra):
    """Grouped star factor with split leg colour, before the fixed wedge phase."""
    other=[i for i in range(3) if i!=colour]
    pending=Counter()
    for real,sign in ((other[0],1),(other[1],-1)):
        pattern=tuple(int(i not in (colour,real)) for i in range(3))
        for (powers,ell,projection),weight in S.grouped_local(pattern,degree,extra).items():
            beta=tuple(P.F(3,2)+extra.count(i)+k-int(i==colour) for i,k in enumerate(powers))
            q=P.F(3,2)+ell
            assert 0<min(beta) and max(beta)<q and sum(beta)>=q
            pending[beta,q,projection]+=sign*weight
    out=Counter()
    for (beta,q,projection),weight in pending.items():
        if not weight:
            continue
        assert sum(beta)>q
        for side,value in P.star(beta,q).items():
            out[side+projection]+=weight*value
    return S.nonzero(out)

def branches(spec,inserted,word):
    weights={((),(0,)*len(spec),(0,)*len(spec)):1}
    segments={}
    for j,(u,v) in enumerate(spec):
        segments[u,inserted+j]=((u,v),j,-1)
        segments[inserted+j,v]=((u,v),j,1)
    for e in word:
        if e in segments:
            parent,j,affine=segments[e]
        else:
            assert e not in spec and 0<=e[0]<3 and 3<=e[1]<inserted,e
            parent=e;affine=0
        nxt=Counter()
        for (w,a,b),co in weights.items():
            nxt[(tuple(sorted((*w,parent))),a,b)]+=co
            if affine<0:
                nxt[w,S.bump(a,j),b]-=co
            if affine>0:
                nxt[w,a,S.bump(b,j)]+=co
        weights=S.nonzero(nxt)
    return weights

def beta(p,q):
    return P.F(factorial(p)*factorial(q),factorial(p+q+1))

def select(colours,alphas,mus,word):
    """Exact coefficient in grouped original chart. See k3m_mixed_notes.md."""
    s=len(colours)+1
    m=s+3
    V=m+3
    assert len(alphas)==m+2 and len(mus)==s
    assert all(type(e) is int and e>=0 for e in (*alphas,*mus))
    assert all(p in (0,1,2) for p in colours)
    assert sum(alphas)+sum(mus)==2*m-2+len(word)
    spec=((0,3),*((p,7+i) for i,p in enumerate(colours)))
    out=Counter()
    for (marks,left,right),sign in branches(spec,V,word).items():
        chart=tuple(1+i for i in range(6))
        extras=tuple(tuple(p for p,vv in marks if vv==v) for v in range(7,V))
        h0=mus[0]-1-left[0]-right[0]
        if h0<0:
            continue
        seed_degrees=S.bump(tuple(alphas[v-1] for v in chart),2,h0)
        seed=P.base.contractions(seed_degrees,tuple((p,v) for p,v in marks if v<7))
        scalar=sign*comb(seed_degrees[2],h0)*beta(h0+right[0],left[0])
        for j,(p,v) in enumerate(spec[1:],1):
            n=mus[j]-1-left[j]-right[j]
            if n<0:
                seed={}
                break
            factor=Counter()
            for u in (range(n+1) if p else (0,)):
                h=n-u; e=alphas[v-1]
                w=comb(e+h,h)*beta(h+right[j],u+left[j])/factorial(u)
                for k,c in leaf(p,e+h,extras[j-1]).items():
                    factor[S.bump(k,7+p,u) if u else k]+=w*c
            seed=P.base.mul(seed,S.nonzero(factor))
        for key,w in seed.items():
            out[key]+=scalar*w
    # In this grouped chart, the global orientation exponent
    # s(s-1)/2+(s-1) cancels the sum of the local wedge exponents j+1.
    return S.nonzero(out)

def moments(ans):
    G=P.derivative_groups(P.Proxy(ans),(0,)*10)
    a=P.reduced_moments(G)
    b=P.reduced_moments(G,True)
    x=P.integrate_moments(a)
    y=P.integrate_moments(b)
    assert x==y
    return x,(len(ans),len(a),len(b))

def replay():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--all",action="store_true",
                        help="also replay three extra mixed K35 coefficients")
    args=parser.parse_args()
    P.use_base(args.root)
    assert all(leaf(0,d,())=={k:-v for k,v in S.leaf(d,())[0].items()} for d in range(5))
    no_word=()
    ans,r=moments(select((),(1,1,0,0,1,2),(1,),no_word))
    assert ans==(P.F(391,6237),-P.F(527,83160))
    ans,r=moments(select((),(1,0,0,0,1,2),(3,),((0,7),)))
    assert ans==(P.F(3757073,53071200),-P.F(697483,97297200))
    word=((1,5),(2,6))
    cases=[
      (1,(8,0,0,0,0,0,0),(1,1),(-2971564429,8249586345000,1103,30218265)),
      (2,(7,0,0,0,0,0,0),(1,2),(260925373,115783668000,-787213289,3447990374400)),
      (1,(7,0,0,0,0,0,1),(1,1),(4245550523,1979900722800,-1310921371,6033983155200)),
      (2,(8,0,0,0,0,0,0),(1,1),(393356533,549972423000,-2143291,29578348800)),
      (2,(7,0,0,0,0,0,1),(1,1),(26480893603,16499172690000,-140157031,861997593600)),
    ]
    for c,e,u,(A,B,C,D) in cases if args.all else cases[:2]:
        ans,r=moments(select((c,),e,u,word))
        assert ans==(P.F(A,B),P.F(C,D))
        print("mixed terminal",c,"lambda powers",e,"virtual powers",u,
              "Laurent and exact moment counts",r,*map(str,ans),flush=True)

if __name__=="__main__":
    replay()

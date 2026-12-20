#!/usr/bin/env python3
"""Generic level-two word reduction for an invariant universal moment.

Usage: this.py B20|B11|B101|B120 [--full-invariant] [--json].
For another input: this.py m '[ [x_power,y_power,"coefficient"], ... ]'.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb,lcm
from itertools import product
import hashlib,json,sys
from period_six_star_logged_euler_word_replay import term,comb as add,mul,poly,scale,powr,sh
from period_even_dilog_radial_euler_word_replay import bas,TL,evaluate,entire_const

def norm(P):return {w:c for w,c in P.items() if c}

def invert(P):
    out=Counter()
    for (p,q),c in P.items():
        for k in range(q+1):out[p+k,q-k]+=c*(-1)**(p+k)*comb(q,k)
    return norm(out)

def reflect(P):return {(q,p):c for (p,q),c in P.items()}

def average(P):
    orbit=[P,reflect(P),invert(P),reflect(invert(P)),invert(reflect(P)),reflect(invert(reflect(P)))]
    out=Counter()
    for W in orbit:
        for k,c in W.items():out[k]+=c/6
    return norm(out)

def prepare(Q,R=None):
    assert invert(Q)==Q and reflect(Q)==Q
    if R is not None:
        assert average(R)==Q
    else:R=Q
    # Plane integral equals twice the disk integral with this polynomial.
    P=Counter()
    for V in (R,invert(R)):
        for k,c in V.items():P[k]+=c/2
    return norm(P)

@lru_cache(None)
def cos_plain(r):
    return powr(add(term(a=(0,)),poly(1,'A'),poly(1,2)),r)

def words(m,Q,R=None):
    D=prepare({k:F(v) for k,v in Q.items()},None if R is None else {k:F(v) for k,v in R.items()})
    K=max((r for _,r in D),default=0)
    den=2**(m-1)*lcm(*range(1,m+K+1,2))*lcm(*(v.denominator for v in D.values()))
    P=[Counter() for _ in range(m+K+1)]
    def contribution(p,ell,r,q,rad,pref):
        for a in range(p+1):
            for b in range(ell+1):
                for c in range(r+1):
                    h=a+b+c
                    if h%2:continue
                    f=pref*comb(p,a)*comb(ell,b)*comb(r,c)*F((-6)**(h//2),h+1)
                    main=mul(mul(bas(0,p-a),cos_plain(r-c)),TL(q+b,rad))
                    for e in range(ell-b+1):
                        g=f*comb(ell-b,e)*F(den*2**e,2**(ell-b-e))
                        assert g.denominator==1
                        for w,v in mul(main,bas(1,ell-b-e)).items():P[h//2+e][w]+=g.numerator*v
    for (p,r),co in D.items():
        pref=co*(-1)**(p+r+1)*2**m
        for ell in range(m):
            for q in (0,1):
                j=m-ell-q
                contribution(m-1-ell,ell,r,q,j+p,pref*m*comb(m-1,ell)/2**j)
        if r:
            for ell in range(m+1):
                j=m-ell
                contribution(m-ell,ell,r-1,0,j+p,pref*r*comb(m,ell)/2**j)
    Z=[{():1}]; out=Counter()
    for _ in range(len(P)-1):
        u=Counter()
        for w,a in Z[-1].items():
            for v,b in sh((0,1),w).items():u[v]-=a*b
        Z.append(dict(u))
    for d,V in enumerate(P):
        for (u,w),v in evaluate(norm(V)).items():
            for s,a in Z[d].items():
                for z,b in sh(u,s).items():out[z,w]+=v*a*b
    return {x:F(c,2*den) for x,c in out.items() if c and not entire_const(x[0])}

CASES={
   'B20':(6,{(0,0):1},None),
   'B11':(4,{(2,0):1,(1,1):-1,(0,2):1},{(2,0):F(3,2)}),
   'B101':(4,{(3,0):2,(2,1):-3,(1,2):-3,(0,3):2},{(2,1):-6}),
   'B120':(4,{(4,0):1,(3,1):-2,(2,2):3,(1,3):-2,(0,4):1},{(4,0):F(3,2)}),
}
if __name__=='__main__':
    key=sys.argv[1]
    if key in CASES:
        m,Q,R=CASES[key]
    else:
        m,Q,R=int(key),{(p,q):F(c) for p,q,c in json.loads(sys.argv[2])},None
    assert m>=4 and m%2==0
    W=words(m,Q,None if '--full-invariant' in sys.argv else R)
    digest_data=json.dumps([[a,b,str(c)] for (a,b),c in sorted(W.items())],separators=(',',':'))
    digest=hashlib.sha256(digest_data.encode()).hexdigest()
    pins={'B20':(3790,'8ac6df5f03a30e940192d9d6f5b4f3c641ebf6d203f1773c017c48e23eec1a02'),'B11':(442,'3a9bb7b48e5a1d7dfa2785d4fb3d823f81592085379ff6a2bdd3aff70dd84f9a'),'B101':(2069,'01d7d63ae2be146aaa1e550c13968ecbc7e0e340a6e8968550da36773af429ad'),'B120':(705,'769d2da252b723db538b41ee240b8db629674a5f5354081eb18ae3b9255cad09')}
    if key in pins and '--full-invariant' not in sys.argv:assert (len(W),digest)==pins[key]
    print(key,len(W),digest,flush=True)
    if '--json' in sys.argv:print(digest_data)

#!/usr/bin/env python3
"""Exact homogeneous level-two Euler-word computation for even bare moments."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb as choose, lcm
from period_six_star_logged_euler_word_replay import (
    sh,term,comb as add,mul,scale,powr,poly,T,entire_const,transform,numerical_words
)

@lru_cache(None)
def bas(o,p):
    # A=log x+Li_1(x)-Li_1(xv); B=-log^2(x)/2-Li_2(x)-Li_2(xv).
    P=add(scale(T,-1),poly(1,'A'),scale(poly(1,2),-1))
    Q=add(scale(powr(T,2),-1),scale(poly(2,'A'),-2),scale(poly(2,2),-2))
    return powr(P,p) if o==0 else powr(Q,p)

@lru_cache(None)
def TL(q,j):
    return mul(powr(T,q),powr(term(v=(0,),c=-1),j))

def collect_input(m,extra=0,normalization=1):
    denom=2**(m-1+extra)*lcm(*range(1,m,2))
    out=[Counter() for _ in range(m)]
    for ell in range(m):
        p=m-1-ell
        for q in (0,1):
            j=m-ell-q
            pref=F(-2**m*m*choose(m-1,ell)*normalization,2**(j+extra))
            for a in range(p+1):
                for b in range(ell+1):
                    if (a+b)%2:continue
                    d=(a+b)//2
                    f=pref*choose(p,a)*choose(ell,b)*F((-6)**d,a+b+1)
                    main=mul(bas(0,p-a),TL(q+b,j+extra))
                    for e in range(ell-b+1):
                        g=f*choose(ell-b,e)*2**e*denom/2**(ell-b-e)
                        assert g.denominator==1
                        g=g.numerator
                        D=mul(main,bas(1,ell-b-e))
                        for w,c in D.items():out[d+e][w]+=g*c
    return denom,[dict((w,c) for w,c in z.items() if c) for z in out]

def evaluate(P):
    out=Counter()
    for (aw,vw),c in P.items():
        if not vw:
            out[(),(0,)+aw]-=2*c # boundary at v=0
        # boundary at v=1
        for (u,w),a in transform(vw).items():
            for alpha,g in ((0,2),(1,-1),(-1,-1)):
                for z,d in sh(aw,w).items():out[u,(alpha,)+z]+=c*a*g*d
        if not vw:continue
        lead=vw[0]
        assert lead in (0,2)
        alphas=((0,2),) if lead==0 else ((0,2),(1,-2))
        for b,f in [(lead,-1),(3,1)]:
            for (u,w),a in transform((b,)+vw[1:]).items():
                for z,d in sh(aw,w).items():
                    for alpha,g in alphas:out[u,(alpha,)+z]+=c*f*a*d*g
    return {(w,z):c for (w,z),c in out.items() if c and not entire_const(z)}

def exact_bare_words(m,extra=0,normalization=1):
    out=Counter()
    powers=[{():1}]
    for _ in range(m-1):
        Z=Counter()
        for w,c in powers[-1].items():
            for z,a in sh((0,1),w).items():Z[z]-=a*c
        powers.append(dict(Z))
    den,inputs=collect_input(m,extra,normalization)
    for j,P in enumerate(inputs):
        for (u,w),c in evaluate(P).items():
            assert len(u)+len(w)+2*j==2*m+extra
            for z,a in powers[j].items():
                for s,b in sh(u,z).items():out[s,w]+=c*a*b
    return {p:F(c,2*den) for p,c in out.items() if c and not entire_const(p[0])}

if __name__=='__main__':
    import sys,json,hashlib
    m=int(sys.argv[1]) if len(sys.argv)>1 else 4
    extra=int(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2].isdigit() else 0
    normalization=1 if extra==0 else (3*2**(extra-1))
    R=exact_bare_words(m,extra,normalization)
    data=json.dumps([[a,b,str(c)] for (a,b),c in sorted(R.items())],separators=(',',':'))
    digest=hashlib.sha256(data.encode()).hexdigest()
    known={4:(258,'6203026827cdb5bdfda7959de2b9e0c96e1061fb959a2560d16e7a9f983a3dd9'),6:(3790,'8ac6df5f03a30e940192d9d6f5b4f3c641ebf6d203f1773c017c48e23eec1a02')}
    if m in known and extra==0:assert (len(R),digest)==known[m]
    print(m,extra,len(R),digest,flush=True)
    if '--json' in sys.argv:print(data)
    if '--numeric' in sys.argv:
        val=numerical_words(R)
        if m in (4,6) and extra==0:assert abs(val-{4:71.50608179656193,6:-705.9753773105792}[m])<5e-5
        print(val)

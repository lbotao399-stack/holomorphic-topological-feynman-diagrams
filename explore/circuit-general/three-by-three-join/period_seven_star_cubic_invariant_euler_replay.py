#!/usr/bin/env python3
"""Exact level-two weight-eleven vector of the first seven-star cubic moment."""
from collections import Counter
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from period_six_star_logged_euler_word_replay import term, comb as add,mul,poly,scale,powr,T,sh,numerical_words
from period_even_dilog_bare_euler_word_replay import bas,TL,evaluate,entire_const

@lru_cache(None)
def cos_plain(r):
    return powr(add(scale(T,-1),poly(1,'A'),poly(1,2)),r)

def cubic_words():
    M=4
    P=[Counter() for _ in range(M+2)]
    def contribution(p,ell,r,q,j,extra,pref):
        for a in range(p+1):
            for b in range(ell+1):
                for c in range(r+1):
                    h=a+b+c
                    if h%2:continue
                    f=pref*comb(p,a)*comb(ell,b)*comb(r,c)*F((-6)**(h//2),h+1)
                    main=mul(mul(bas(0,p-a),cos_plain(r-c)),TL(q+b,j+extra))
                    for e in range(ell-b+1):
                        # bas(1,k) is the kth power of twice the ordinary D1 term.
                        g=f*comb(ell-b,e)*F(2**e,2**(ell-b-e))
                        for w,v in mul(main,bas(1,ell-b-e)).items():P[h//2+e][w]+=g*v
    for ell in range(M):
        for q in (0,1):
            j=M-ell-q
            pref=F(-24*2**M*M*comb(M-1,ell),2**(j+2))
            contribution(M-1-ell,ell,1,q,j,2,pref)
            contribution(M-1-ell,ell,0,q,j,3,-pref/2)
    for ell in range(M+1):
        j=M-ell
        contribution(M-ell,ell,0,0,j,2,F(-24*2**M*comb(M,ell),2**(j+2)))
    Z=[{():1}]
    out=Counter()
    for _ in range(len(P)-1):
        r=Counter()
        for w,a in Z[-1].items():
            for v,b in sh((0,1),w).items():r[v]-=a*b
        Z.append(dict(r))
    for d,R in enumerate(P):
        for (u,w),v in evaluate({k:n for k,n in R.items() if n}).items():
            assert len(u)+len(w)+2*d==11
            for s,a in Z[d].items():
                for z,b in sh(u,s).items():out[z,w]+=v*a*b/2
    return {x:c for x,c in out.items() if c and not entire_const(x[0])}

if __name__=='__main__':
    import sys,json,hashlib
    R=cubic_words()
    data=json.dumps([[a,b,str(c)] for (a,b),c in sorted(R.items())],separators=(',',':'))
    digest=hashlib.sha256(data.encode()).hexdigest()
    assert len(R)==2069 and digest=='01d7d63ae2be146aaa1e550c13968ecbc7e0e340a6e8968550da36773af429ad'
    print(len(R),digest,flush=True)
    if '--json' in sys.argv:print(data)
    if '--numeric' in sys.argv:
        z=numerical_words(R)
        assert abs(z+784.8321010763193)<3e-6
        print(z,flush=True)

#!/usr/bin/env python3
"""Gaussian tests at arbitrarily unequal (not fixed-ratio) heat cutoffs."""
import mpmath as mp
mp.mp.dps=60

def base(t0,t1,t2,A,B,C):
    ea=4*t0
    U=t0/t1
    V=t0/t2
    alpha=1+ea*A
    beta=ea*B
    gamma=ea*C
    m=mp.sqrt(U)
    def f(w):
        other=beta+w*w
        q=alpha+other
        p=alpha*other+q*gamma
        return 4*w*w*V**mp.mpf("1.5")/(3*p*(p+q*V)**mp.mpf("1.5"))
    cuts=sorted({mp.mpf(0),m,*(10**mp.mpf(j) for j in range(-36,36)
                            if 10**mp.mpf(j)<m)})
    return 4*mp.pi**3*mp.sqrt(t0)*mp.quad(f,cuts)

K=4*mp.pi**4/3
for rates in [(1,2,mp.mpf(1)/2),(3,mp.mpf(1)/2,1)]:
    first=[]
    full=[]
    for p in (4,8,14,20):
        t=10**mp.mpf(-p)
        ax,ay,az=(t**k for k in rates)
        c=4*mp.pi**3/(3*mp.sqrt(ax+ay+az))
        first.append(abs(base(ax,ay,az,1,1,0)/(4*ax)-c+K))
        px=base(ax,ay,az,1,2,4)
        py=base(ay,ax,az,2,1,4)
        pz=base(az,ax,ay,4,1,2)
        sm=px/(4*ax)-py-(5+1/(4*az))*pz
        full.append(abs(sm+K*(mp.sqrt(6)-mp.sqrt(3))))
    assert all(x>y for x,y in zip(first,first[1:])) and first[-1]<mp.mpf(".003")
    assert all(x>y for x,y in zip(full,full[1:])) and full[-1]<mp.mpf(".02")
    print("time exponents",*[mp.nstr(k) for k in rates],
          "selected finite-part errors",*[mp.nstr(e,8) for e in first],
          "summed errors",*[mp.nstr(e,8) for e in full])

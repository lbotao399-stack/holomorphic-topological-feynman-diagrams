from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial,prod
from functools import lru_cache
from sympy.polys.rings import ring
import k5_q7 as base

def calculate(a,c,w,k,n=13):
    q=F(n,2); K,u,v=base.K,base.u,base.v
    G=u*u-base.d*base.d
    beta={e:q-x for e,x in zip(base.K5,a)}
    d={i:2*q-sum(x for e,x in beta.items() if i in e) for i in range(5)}
    tr=tuple(i for i in range(5) if i not in(c,w))
    sz=tuple(d[i] for i in tr)
    sw=tuple(base.lookup(beta,i,w) for i in tr)
    dr=tuple(beta[e] for e in combinations(tr,2))
    num,_=base.gamma_prod(beta.values())
    R,z0,z1,z2,w0,w1,w2=ring("z0,z1,z2,w0,w1,w2",K.to_domain())
    az,bz=(z0-z1+1)/2,(z0-z2+R(u*u))/2
    aw,bw=(w0-w1+1)/2,(w0-w2+R(u*u))/2
    def gram(a,b,c,d):
        return R(u*u)*a*c-R(base.d)*(a*d+b*c)+b*d
    Z=R(G)*z0-gram(az,bz,az,bz)
    W=R(G)*w0-gram(aw,bw,aw,bw)
    D=R(G)*(z0+w0)-2*gram(az,bz,aw,bw)
    poly=R.zero
    for j in range(k//2+1):
        sphere=F(prod(range(1,2*j,2)),prod(n-2+2*i for i in range(j)))
        poly+=R(K(4**j*comb(k,2*j)*sphere))*D**(k-2*j)*(Z*W)**j
    print("poly",k,len(poly),flush=True)
    @lru_cache(None)
    def scalar(b,m):
        shifted=tuple(x-i for x,i in zip(b,m))
        from odd_three_point import star
        assert all(x<q for x in shifted) and sum(shifted)>q
        bad=[i for i,x in enumerate(shifted) if x<=0]
        if not bad:
            div,_=base.gamma_prod(shifted)
            return base.convert(base._unit_star(shifted,q))/K(div)
        assert len(bad)==1
        C,=bad
        inv=tuple(2*q-sum(shifted) if j==C else x for j,x in enumerate(shifted))
        assert all(0<x<q for x in inv)
        div,_=base.gamma_prod(inv)
        sides=base.side
        tf=tuple(sides[j]/prod(sides[l] for l in range(3) if l!=C) if j==C
                 else 1/sides[j] for j in range(3))
        fac=prod(sides[3-C-j]**int(-2*x) for j,x in enumerate(shifted) if j!=C)
        P=sum(tf)
        assert P==base.perimeter/prod(sides[l] for l in range(3) if l!=C)
        return fac*sum((K(g)*prod(r**a for r,a in zip(tf,ex))*P**h
                        for (*ex,h), g in star(inv,q).items()),K.zero)/K(div)
    grouped={}
    for e,C in poly.items():
        x,y=e[:3],e[3:]
        grouped[x]=grouped.get(x,K.zero)+C*scalar(sw,y)
    N=sum((X*scalar(sz,x) for x,X in grouped.items()),K.zero)
    density=N/G**k
    terms=base.monomials(density)
    print("Laurent terms",len(terms),flush=True)
    direct_factor,direct_pi_power=base.gamma_prod(dr)
    assert direct_pi_power==3
    result=[F(0),F(0)]
    for A,B,C,coeff in terms:
        row=base._with_measure(A-int(2*dr[1]),B-int(2*dr[2]),C,q)
        for j,x in enumerate(row):
            result[j]+=coeff*num*x
    return tuple(result)

if __name__=="__main__":
    # Independent q13 table body SHA256 e9e3b7b791f37d5ff3b2a4a4a5d581faca6ef25c88bf5097718316c88dca7067.
    tests=(("1126641666",0,1,1,(-F(684103,4325376000),F(471057111,15118284881920))),
           ("1136541666",0,1,2,(F(7563,360448000),F(7100853,15118284881920))),
           ("1144535646",1,0,3,(F(1860599,275251200),-F(905989239,1322849927168))),
           ("1334343666",2,0,2,(-F(1,1081344000),F(20743,1374389534720))))
    for label,c,w,k,expected in tests:
        out=calculate(tuple(map(int,label)),c,w,k)
        assert out==expected,(label,out,expected)
        print(label,out,flush=True)

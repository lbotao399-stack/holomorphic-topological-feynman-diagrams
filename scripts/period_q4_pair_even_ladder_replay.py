#!/usr/bin/env python3
"""Exact replay for weighted K3,3+e three-point factorization."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod

import sympy as s

G = ((0,1),(0,3),(1,3),(2,3),(0,4),(0,5),(1,4),(1,5),(2,4),(2,5))
A = ((0,1),(0,3),(0,4),(1,3),(1,4),(3,4))
B = ((2,3),(2,4),(2,5),(3,4),(3,5),(4,5))
stars = ((1,2,3),(4,6,8),(5,7,9),(3,8,9))


def rows(edges):
    """All proper nonzero cycle-rank subsets, for positive exponents."""
    out = []
    for k in range(1,len(edges)):
        for ids in combinations(range(len(edges)), k):
            comps = [{v} for v in {i for e in edges for i in e}]
            h = 0
            for i in ids:
                u,v = edges[i]
                c = next(c for c in comps if u in c)
                d = next(d for d in comps if v in d)
                if c is d:
                    h += 1
                else:
                    comps.remove(c)
                    comps.remove(d)
                    comps.append(c|d)
            if h:
                out.append((h,ids))
    return out


R,RA,RB = map(rows,(G,A,B))


def valid(rr,a,q):
    return min(a)>0 and all(sum(a[i] for i in ids)>q*h for h,ids in rr)


def powers(n,total,cap):
    if n==0:
        if total==0:
            yield ()
        return
    for p in range(max(1,total-(n-1)*cap),min(cap,total-n+1)+1):
        for suffix in powers(n-1,total-p,cap):
            yield (p,)+suffix


def balance(a,q):
    return sum(a[i] for i in (0,1,4,5))==2*q==sum(a[i] for i in (0,2,6,7))


def gamma(n):
    return factorial(n-1)


def factor(a,q):
    assert balance(a,q)
    b=[q-t for t in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=[sum(w)//2-w[i] for i in (2,1,0)]
    assert sum(w)%2==0 and 0<min(h)<=max(h)<q
    a1=(a[0],a[1],a[4],a[2],a[6],h[0])
    a2=(a[3],a[8],a[9],*(q-x for x in h))
    assert sum(a1)==sum(a2)==3*q
    assert valid(RA,a1,q) and valid(RB,a2,q)
    f=F(gamma(q)*gamma(b[5])*gamma(b[7]),gamma(q-h[0])*prod(map(gamma,h)))
    return f,a1,a2


def tetrahedron(edges,a,q):
    """Instantiate the repository's integer wheel Laurent-residue theorem."""
    all_v=sorted({i for e in edges for i in e})
    lookup=dict(zip(edges,a))
    def edge(i,j):
        return lookup[tuple(sorted((i,j)))]
    hub,*rim=all_v
    spokes=[q-edge(hub,i) for i in rim]
    rim_p=[q-edge(i,j) for i,j in zip(rim,rim[1:]+rim[:1])]
    d=[q-1-p for p in rim_p]
    c=[sum(2*q-2*spokes[j]-rim_p[j-1]-rim_p[j] for j in range(i+1)) for i in range(3)]
    assert c[-1]==0
    loc=[j for cj,dj in zip(c,d) for j in range(cj-dj,cj+dj+1,2)]
    assert len({i%2 for i in loc})==1
    N=Counter((i-min(loc))//2 for i in loc)
    w,x=s.symbols("w x")
    pri={}
    for j,n in N.items():
        for k in range(1,n+1):
            P=s.prod((w-l)**(-m) for l,m in N.items() if l!=j)
            pri[j,k]=s.diff(P,w,n-k).subs(w,j)/factorial(n-k)
    F0=0
    for (j,k),p0 in pri.items():
        for (l,t),p1 in pri.items():
            F0+=(-1)**(sum(N.values())+t)*comb(k+t-2,k-1)*p0*p1/(x+l-j)**(k+t-1)
    M=F(2,factorial(2*q-2))*x*x*s.prod(x*x-j*j for j in range(1,q-1))
    z0=0
    coeff=Counter()
    for item in s.Add.make_args(s.apart(M*F0,x)):
        coeff0,part=item.as_independent(x)
        base,exponent=part.as_base_exp()
        u,shift=-int(exponent),int(base.subs(x,0))
        coeff[u]+=coeff0
        z0-=coeff0*sum((F(1,k**u) for k in range(1,q-1+shift)),F(0))
    assert coeff[1]==0
    prefactor=prod(gamma(b)*factorial(e) for b,e in zip(spokes,d))
    return prefactor*(z0+sum(c*s.Symbol("z"+str(j)) for j,c in coeff.items() if c))


from functools import lru_cache
from itertools import product

X=s.symbols("C X0 Y0 X1 Y1")
C,X0,Y0,X1,Y1=X
r,t=s.symbols("r t")
p=(t-r-1)/2
L=((X0+1-Y0)/2,(X1+1-Y1)/2)
ip=((X0-L[0]**2,(X0+X1-C)/2-L[0]*L[1]),
    ((X0+X1-C)/2-L[0]*L[1],X1-L[1]**2))
Ds=(X0+r+2*p*L[0],X1+r+2*p*L[1])

@lru_cache(None)
def wick(a,b):
    if a+b==0:return s.Integer(1)
    if a+b<0:return s.Integer(0)
    if a:
        return ( (a-1)*ip[0][0]*wick(a-2,b) if a>1 else 0 ) + ( b*ip[0][1]*wick(a-1,b-1) if b else 0 )
    return (b-1)*ip[1][1]*wick(0,b-2) if b>1 else s.Integer(0)

@lru_cache(None)
def pol(q,m,n):
    z=0
    for a,b in product(range(m+1),range(n+1)):
        if (a+b)%2:continue
        k=(a+b)//2
        z+=comb(m,a)*comb(n,b)*Ds[0]**(m-a)*Ds[1]**(n-b)*2**(a+b)*(
            (r-p*p)**k*wick(a,b)/prod(2*q-1+2*j for j in range(k)))
    return s.Poly(z,r,t,*X).terms()

def candidates(a,q,delta):
    d0,d1=delta
    if sum(a[i] for i in (0,1,4,5))!=2*q-d0 or sum(a[i] for i in (0,2,6,7))!=2*q-d1:return
    if not valid(R,a,q):return
    b=[q-i for i in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=2*q+d0+d1-b[0]-w[2]
    eff={}
    for (i,j,*nu),ratio in pol(q,d0,d1):
        ra=(b[0],b[1],b[4],b[2],b[6],q-h)
        ra=tuple(q-x+k for x,k in zip(ra,(*nu,-sum(nu))))
        hp=h-d0-d1+i+j
        rb=(a[3],a[8],a[9],q-hp,q-(w[0]-hp+i),q-(w[1]-hp+j))
        eff[ra,rb]=eff.get((ra,rb),0)+ratio
    eff={k:v for k,v in eff.items() if v}
    if any(not valid(RA,ra,q) or max(ra)>=q or not valid(RB,rb,q) or max(rb)>=q for ra,rb in eff):return
    return eff


@lru_cache(None)
def zcoef(e,a,q):
    A0=dict(zip(e,a))
    def gi(x,y): return q-A0[tuple(sorted((x,y)))]
    hub,*rim=sorted(set(sum(e,())))
    spokes=[gi(hub,x) for x in rim]
    rp=[gi(x,y) for x,y in zip(rim,rim[1:]+rim[:1])]
    d=[q-1-p for p in rp]
    c=[sum(2*q-2*spokes[j]-rp[j-1]-rp[j] for j in range(i+1)) for i in range(3)]
    ll=[j for cj,dj in zip(c,d) for j in range(cj-dj,cj+dj+1,2)]
    N=Counter((i-min(ll))//2 for i in ll)
    pri={}
    for j,n in N.items():
      cs=[F(1)]+[F(0)]*(n-1)
      for l,m in N.items():
        if l==j:continue
        ts=[F((-1)**k*comb(m+k-1,k),(j-l)**(m+k)) for k in range(n)]
        cs=[sum(cs[t]*ts[k-t] for t in range(k+1)) for k in range(n)]
      for k in range(1,n+1):pri[j,k]=cs[n-k]
    def mus(j):
        c=[F(2,factorial(2*q-2))]+[F(0)]*4
        for h in range(q-1):
           f=(j*j-h*h,2*j,1)
           c=[sum(c[i-k]*f[k] for k in range(min(i,2)+1)) for i in range(5)]
        return c
    out=Counter()
    rat=0
    for (j,k),p0 in pri.items():
      for (l,t),p1 in pri.items():
        u=k+t-1
        for m in range(1,u+1):
            d0=(-1)**(sum(N.values())+t)*comb(k+t-2,k-1)*p0*p1*mus(j-l)[u-m]
            out[m]+=d0
            rat-=d0*sum((F(1,h**m) for h in range(1,q-1+l-j)),F(0))
    assert all(v==0 for k,v in out.items() if k!=3)
    return (rat+out[3]*s.Symbol('z3'))*prod(gamma(b)*factorial(e) for b,e in zip(spokes,d))*F(gamma(q),prod(gamma(q-i) for i in a))

Q=s.symbols("Q")
for d in [(2,0),(1,1)]:
 assert set(w for w,_ in pol(Q,*d))==set(w for w,_ in pol(4,*d))
for k in [0,1,2]:
 vals=[]
 q=4+2*k
 for d,aa in [((2,0),(1,1,3,1,1,3,3,1,3,3)),((1,1),(1,2,2,1,2,2,2,2,3,3))]:
  aa=tuple(z+k for z in aa)
  ee=candidates(aa,q,d)
  val=s.expand(F(prod(gamma(q-i) for i in aa),gamma(q))*sum(v*zcoef(A,ra,q)*zcoef(B,rb,q) for (ra,rb),v in ee.items()))
  vals.append(val)
  print(q,d,len(ee),val)
 z=s.Symbol("z3"); c2=[v.coeff(z,2) for v in vals]
 print("cancel",s.expand(c2[1]*vals[0]-c2[0]*vals[1]))
 expected={4: F(41,37800)-4*s.Symbol('z3')/1575,6:F(9851,32591268864000)-17*s.Symbol('z3')/62868960000,8:-F(867748571,148587002168135731200000)+34799*s.Symbol('z3')/7165654039744200000}
 assert s.expand(c2[1]*vals[0]-c2[0]*vals[1]-expected[q])==0



#!/usr/bin/env python3
"""Exact enumeration and replay of the full q=5 nonnegative-deficit K6 slice."""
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

@lru_cache(None)
def screen(E,aa,q):
    b=[q-x for x in aa]
    if min(b)<0 or max(b)>=q:return False
    cleared=tuple(e for e,b0 in zip(E,b) if b0)
    if len({x for e in cleared for x in e})!=len({x for e in E for x in e}):return False
    items=tuple(a for a,b0 in zip(aa,b) if b0)
    return valid(rows(cleared),items,q)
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
    if any(not screen(B,rb,q) for ra,rb in eff):return
    return eff


from itertools import permutations
perms=[]
for r0 in permutations((3,4,5)):
    d={0:0,1:1,2:2,3:r0[0],4:r0[1],5:r0[2]}
    perms.append([G.index(tuple(sorted((d[i],d[j])))) for i,j in G])

@lru_cache(None)
def jz(E,aa,q):
    b=tuple(q-x for x in aa)
    if all(b):
        return F(gamma(q),prod(gamma(x) for x in b))*tetrahedron(E,aa,q)
    g=[(u,v,a) for (u,v),a,b0 in zip(E,aa,b) if b0]
    pref=F(gamma(q),prod(gamma(x) for x in b if x))
    while len({v for u,v,a in g}|{u for u,v,a in g})>2:
        deg=Counter(i for u,v,a in g for i in (u,v))
        v=next(v for v,k in deg.items() if k==2)
        (u,x,a),(w,y,b0)=[row for row in g if v in row[:2]]
        A0=u+x-v
        B0=w+y-v
        assert A0!=B0
        g=[row for row in g if v not in row[:2]]+[(A0,B0,a+b0)]
        pref*=F(gamma(a)*gamma(b0),gamma(a+b0))
    return pref*F(prod(gamma(q-a) for _,_,a in g),gamma(q))


def chain(q,a,b):
    if not(0<a<q and 0<b<q and a+b>q):raise ValueError((a,b))
    return F(gamma(q-a)*gamma(q-b)*gamma(a+b-q),
             gamma(a)*gamma(b)*gamma(2*q-a-b))
def jneg(E,aa,q):
    ww=dict(zip(E,(q-z for z in aa)))
    def get(x,y):return ww[tuple(sorted((x,y)))]
    neg=[(e,-v) for e,v in ww.items() if v<0]
    if not neg:return jz(E,aa,q)
    
    (x0,y0),m=neg[0]
    vtx=tuple(sorted({i for e in E for i in e}-{x0,y0}))
    for x,y in [(x0,y0),(y0,x0)]:
      for u,v in [vtx,vtx[::-1]]:
        a,b,b2,c2=get(x,u),get(x,v),get(y,v),get(u,v)
        if not(0<a<q and 0<b<q and a+b>q+m):continue
        tot=F(0)
        try:
            for j in range(m+1):
                c=a+b-q-j
                for l1 in range(m-j+1):
                  for l2 in range(m-j-l1+1):
                    l3=m-j-l1-l2
                    gate=chain(q,b2-l2,c2+c-l3)
                    D0=F(((-1)**l3)*comb(m,j)*prod(q+m-j+k for k in range(j))*factorial(m-j),
                         factorial(l1)*factorial(l2)*factorial(l3))
                    p1=q-b+j+l1+l3
                    p2=q-a+j+l2+l3
                    tot+=D0*F(gamma(c)*gamma(p1)*gamma(p2),
                              gamma(a)*gamma(b)*gamma(p1+p2))*gate
            return tot
        except ValueError:pass
    raise ValueError(("fail all routes",E,aa,q))

from collections import defaultdict
def pmul(a,b,maxd=None):
    n=len(a)+len(b)-1
    if maxd is not None:n=min(n,maxd+1)
    c=[F(0) for _ in range(n)]
    for i,x0 in enumerate(a):
        for j,y0 in enumerate(b[:n-i]):
            c[i+j]+=x0*y0
    return c

@lru_cache(None)
def wheel_coeff(q,key):
    N=dict(key)
    pri={}
    for j,n in N.items():
        h=[F(1)]
        for l,m in N.items():
            if l!=j:
                h=pmul(h,[F((-1)**k*comb(m+k-1,k),(j-l)**(m+k)) for k in range(n)],n-1)
        h += [0]*(n-len(h))
        for k in range(1,n+1):pri[j,k]=h[n-k]
    blocks=defaultdict(F)
    for (j,k),a in pri.items():
        for (l,t0),b in pri.items():
            blocks[j-l,k+t0-1]+=(-1)**(sum(N.values())+t0)*comb(k+t0-2,k-1)*a*b
    poles=defaultdict(F);poly=defaultdict(F)
    for (h,m),v in blocks.items():
        if not v:continue
        # M(h+x)
        p0=[F(2,factorial(2*q-2))]
        for j in range(q-1):
            p0=pmul(p0,[h*h-j*j,2*h,1])
        for i,c in enumerate(p0):
            if i<m:poles[h,m-i]+=c*v
            else:
                for k in range(i-m+1):
                    poly[k]+=c*v*comb(i-m,k)*(-h)**(i-m-k)
    assert not any(poly.values())
    coeff=defaultdict(F)
    for (h,m),v in poles.items():
        assert q-1-h>=1
        coeff[m]+=v
        coeff[0]-=v*sum((F(1,j**m) for j in range(1,q-1-h)),F(0))
    assert coeff.pop(1,0)==0
    return tuple((k,a) for k,a in coeff.items() if a)

def tetrahedron(edges,a,q):
    all_v=sorted({i for e in edges for i in e})
    lookup=dict(zip(edges,a))
    def edge(i,j):return lookup[tuple(sorted((i,j)))]
    hub,*rim=all_v
    spokes=[q-edge(hub,i) for i in rim]
    r=[q-edge(i,j) for i,j in zip(rim,rim[1:]+rim[:1])]
    ds=[q-1-p for p in r]
    cs=[sum(2*q-2*spokes[j]-r[j-1]-r[j] for j in range(i+1)) for i in range(3)]
    assert cs[-1]==0
    loc=[j for c,d in zip(cs,ds) for j in range(c-d,c+d+1,2)]
    N=Counter((i-min(loc))//2 for i in loc)
    pre=prod(gamma(b)*factorial(d) for b,d in zip(spokes,ds))
    return sum(pre*v*(s.Symbol('z'+str(k)) if k else 1) for k,v in wheel_coeff(q,tuple(sorted(N.items()))))

@lru_cache(None)
def jneg_screen(E,aa,q):
    ww=dict(zip(E,(q-z for z in aa)))
    neg=[(e,-v) for e,v in ww.items() if v<0]
    if not neg:return screen(E,aa,q)
    if any(v>=q for v in ww.values()):return False
    def get(x,y):return ww[tuple(sorted((x,y)))]
    for (x0,y0),m in neg:
      vtx=tuple(sorted({i for e in E for i in e}-{x0,y0}))
      for x,y in [(x0,y0),(y0,x0)]:
        for u,v in [vtx,vtx[::-1]]:
          a,b,b2,c2=get(x,u),get(x,v),get(y,v),get(u,v)
          if not(0<a<q and 0<b<q and a+b>q+m):continue
          ok=True
          for j in range(m+1):
            c=a+b-q-j
            for l1 in range(m-j+1):
              for l2 in range(m-j-l1+1):
                l3=m-j-l1-l2
                a0,b0=b2-l2,c2+c-l3
                if not (0<a0<q and 0<b0<q and a0+b0>q):
                    ok=False;break
              if not ok:break
            if not ok:break
          if ok:return True
    return False

from itertools import permutations
alliso=[]
for r0 in permutations((3,4,5)):
  for z0,z1 in ((0,1),(1,0)):
    d={0:z0,1:z1,2:2,3:r0[0],4:r0[1],5:r0[2]}
    alliso.append([G.index(tuple(sorted((d[i],d[j])))) for i,j in G])

@lru_cache(None)
def by_orbit(a,q):
    passes=[False,False]
    u=tuple(sorted(({tuple(a[i] for i in pp) for pp in alliso})))
    for x in u:
        de=tuple(2*q-sum(x[i] for i in ids) for ids in ((0,1,4,5),(0,2,6,7)))
        ff=candidates(x,q,de)
        if ff:
            passes[0]|=all(screen(A,r,q) for r,s in ff)
            passes[1]|=all(jneg_screen(A,r,q) for r,s in ff)
            if passes==[True,True]:break
    return passes


ZERO=(0,)*7
ONE={ZERO:F(1)}
def lin(i):
    return {tuple(int(j==i) for j in range(7)):F(1)}
def k0(x):
    return {ZERO:F(x)} if x else {}
def pscale(a,c):
    return {x:v*c for x,v in a.items()} if c else {}
def sum_poly(*ps):
    d=defaultdict(F)
    for p0 in ps:
        for k,v in p0.items():
            d[k]+=v
    return {k:v for k,v in d.items() if v}
def mul_poly(a,b):
    ans=defaultdict(F)
    for aa,x in a.items():
        for bb,y in b.items():
            ans[tuple(v+w for v,w in zip(aa,bb))]+=x*y
    return {k:v for k,v in ans.items() if v}
def pow_poly(p,n):
    a=ONE
    for _ in range(n):a=mul_poly(a,p)
    return a

from collections import defaultdict
r0,t0,c0,x0,y0,x1,y1=[lin(i) for i in range(7)]
p0=pscale(sum_poly(t0,pscale(r0,-1),k0(-1)),F(1,2))
L0,L1=[pscale(sum_poly(ONE,x,pscale(y,-1)),F(1,2)) for x,y in ((x0,y0),(x1,y1))]
g0=sum_poly(x0,pscale(pow_poly(L0,2),-1))
g1=sum_poly(x1,pscale(pow_poly(L1,2),-1))
g01=sum_poly(pscale(sum_poly(x0,x1,pscale(c0,-1)),F(1,2)),pscale(mul_poly(L0,L1),-1))
D0,D1=[sum_poly(x,r0,pscale(mul_poly(p0,L),2)) for x,L in ((x0,L0),(x1,L1))]
PP=sum_poly(r0,pscale(pow_poly(p0,2),-1))

@lru_cache(None)
def wick_fast(a,b):
    if a+b==0:return ONE
    if a:
        out=[]
        if a>1:out.append(pscale(mul_poly(g0,wick_fast(a-2,b)),a-1))
        if b:out.append(pscale(mul_poly(g01,wick_fast(a-1,b-1)),b))
        return sum_poly(*out)
    return pscale(mul_poly(g1,wick_fast(0,b-2)),b-1) if b>1 else {}

@lru_cache(None)
def pol_fast(q,m,n):
    acc=[]
    D0p=[pow_poly(D0,k) for k in range(m+1)]
    D1p=[pow_poly(D1,k) for k in range(n+1)]
    Pp=[pow_poly(PP,k) for k in range((m+n)//2+1)]
    for a,b in product(range(m+1),range(n+1)):
        if (a+b)%2:continue
        k=(a+b)//2
        pp=mul_poly(mul_poly(D0p[m-a],D1p[n-b]),mul_poly(Pp[k],wick_fast(a,b)))
        factor=F(comb(m,a)*comb(n,b)*2**(a+b),prod(2*q-1+2*j for j in range(k)))
        acc.append(pscale(pp,factor))
    return tuple(sum_poly(*acc).items())

pol_slow=pol
for m,n in ((0,0),(1,0),(2,0),(1,1),(1,2),(2,2),(0,4)):
    assert dict(pol_slow(6,m,n))==dict(pol_fast(6,m,n)),(m,n)
pol=pol_fast

from itertools import product,permutations
from collections import defaultdict
G6=((0,1),(0,2),*( (i,j) for i in range(3) for j in (3,4,5) ))
A5=((0,1),(0,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4))
AP=((0,1),(1,3),(1,4),(0,2),(2,3),(2,4),(0,3),(0,4),(3,4))
PI=((0,1),(0,2),(1,2),(3,4),(3,5),(4,5),(0,3),(1,4),(2,5))
PIperm=[]
for sig in permutations((0,1,2)):
 for side in (0,3):
  vv=tuple(x+side for x in sig)+tuple(x+3-side for x in sig)
  PIperm.append(tuple(PI.index(tuple(sorted((vv[i],vv[j])))) for i,j in PI))
def key(a):return min(tuple(a[i] for i in p) for p in PIperm)
Q3={}
z3,z5=s.symbols('z3 z5')
Q3[key((1,1,2,1,1,2,1,1,2))]=s.Rational(1,6)+5*(z3-z5)/3
Q3[key((1,1,2,1,1,2,2,1,1))]=5*(z3-z5)/3
Q3[key((1,1,2,1,2,1,1,1,2))]=-s.Rational(1,6)+z3/2

def wheelG(E,a,q):
    verts=sorted({x for e in E for x in e})
    degree=Counter(x for e in E for x in e)
    n=len(verts)-1
    hub=next(x for x in verts if degree[x]==n)
    ee=dict(zip(E,a))
    def edge(i,j):return ee[tuple(sorted((i,j)))]
    rim=next(pp for pp in permutations(tuple(x for x in verts if x!=hub)) if all(tuple(sorted((x,y))) in ee for x,y in zip(pp,pp[1:]+pp[:1])))
    spokes=[q-edge(hub,i) for i in rim]
    rr=[q-edge(i,j) for i,j in zip(rim,rim[1:]+rim[:1])]
    ds=[q-1-p for p in rr]
    cs=[sum(2*q-2*spokes[j]-rr[j-1]-rr[j] for j in range(i+1)) for i in range(n)]
    assert cs[-1]==0
    loc=[j for c,d in zip(cs,ds) for j in range(c-d,c+d+1,2)]
    N=Counter((i-min(loc))//2 for i in loc)
    return s.expand(prod(gamma(b)*factorial(d) for b,d in zip(spokes,ds))*sum(co*(s.Symbol('z'+str(k)) if k else 1) for k,co in wheel_coeff(q,tuple(sorted(N.items())))))
def prism_S(a,q):
    rr=dict(zip(PI,a))
    for x in range(6):
        arms=[(e,aa) for e,aa in rr.items() if x in e]
        if sum(a for e,a in arms)!=q:continue
        d={e:aa for e,aa in rr.items() if x not in e}
        neigh={sum(e)-x:aa for e,aa in arms}
        f=F(1)
        for u,v in combinations(sorted(neigh),2):
            aa=neigh[u]+neigh[v]
            e=(u,v)
            if e in d:
                bb=d[e]
                f*=F(gamma(q-aa)*gamma(q-bb),gamma(2*q-aa-bb))
                aa+=bb-q
            d[e]=aa
        es=tuple(sorted(d))
        ix=tuple(d[e] for e in es)
        assert valid(rows(es),ix,q)
        y=s.expand(f*wheelG(es,ix,q))
        if a in Q3: assert s.expand(y-Q3[a])==0
        return y
    return None
RPI=rows(PI)
orbits=tuple(sorted(set(key(a) for a in powers(9,12,2) if valid(RPI,a,3))))
assert len(orbits)==6
for a in orbits:
    z=prism_S(a,3)
    if z is not None:Q3[a]=z
unknown=[a for a in orbits if a not in Q3]
if unknown:
  rels=[]
  def atom(a):
    A=key(tuple(a))
    return Q3[A] if A in Q3 else s.Symbol('R' + ''.join(map(str,A)))
  for a in orbits:
    for abc in ((0,1,2),(3,4,5)):
      for A,B,C in permutations(abc):
        ids=[PI.index(tuple(sorted(e))) for e in ((A,B),(B,C),(A,C),(B,(B+3)%6),(A,(A+3)%6))]
        x,y,z,u,v=ids
        def sh(i,j):
          out=list(a);out[i]+=1;out[j]-=1;return tuple(out)
        rhs=[sh(y,x),sh(y,u),sh(z,x),sh(z,v)]
        if any(not valid(RPI,t,3) or max(t)>=3 for t in rhs):continue
        rels.append((6-2*a[x]-a[y]-a[z])*atom(a) - a[y]*(atom(rhs[0])-atom(rhs[1]))-a[z]*(atom(rhs[2])-atom(rhs[3])))
  sol=s.solve(rels,[atom(a) for a in unknown])
  print('unknown',unknown,'sol',sol,flush=True)
  for a in unknown:
    if atom(a) in sol:Q3[a]=sol[atom(a)]
print("exact prism table",Q3,flush=True)

@lru_cache(None)
def prism_cheap(a,q):
    if q==3:return Q3[a]
    rr=dict(zip(PI,a))
    for x in range(6):
        arms=[(e,aa) for e,aa in rr.items() if x in e]
        k=q-sum(a for e,a in arms)
        if k<0:continue
        tt=0
        neigh={sum(e)-x:aa for e,aa in arms}
        for sp in product(range(k+1),repeat=3):
            if sum(sp)!=k:continue
            f=F(factorial(k),prod(factorial(x) for x in sp))
            d={e:aa for e,aa in rr.items() if x not in e}
            for (u,v),a0 in zip(combinations(sorted(neigh),2),sp):
                aa=neigh[u]+neigh[v]+a0
                e=(u,v)
                if e in d:
                    bb=d[e]
                    f*=F(gamma(q-aa)*gamma(q-bb),gamma(2*q-aa-bb))
                    aa+=bb-q
                d[e]=aa
            es=tuple(sorted(d))
            ix=tuple(d[e] for e in es)
            assert valid(rows(es),ix,q)
            tt+=f*wheelG(es,ix,q)
        return s.expand(tt)
    raise KeyError((q,a))

def drop_A(A,q):
    edges={e:x for e,x in zip(A5,A)}
    if all(x>=0 for x in A):
      edges={e:x for e,x in edges.items() if x}
      verts=sorted({v for e in edges for v in e})
      for v in verts:
        if sum(v in edge for edge in edges)==2:
          ee=[e for e in edges if v in e]
          x,y=(sum(t)-v for t in ee); t=tuple(sorted((x,y)))
          p1,p2=(edges.pop(e) for e in ee)
          factor=chain(q,p1,p2)
          edges[t]=edges.get(t,0)+p1+p2-q
          if edges[t]==0:edges.pop(t)
          assert min(edges.values())>0
          verts=tuple(z for z in verts if z!=v)
          ref={k:i for i,k in enumerate(verts)}
          eds=tuple(sorted(tuple(ref[v] for v in e) for e in edges))
          ee2=tuple(q-edges[tuple(verts[i] for i in e)] for e in eds)
          return factor*jz(eds,ee2,q)
      ee=tuple(edges); aa=tuple(q-x for x in edges.values())
      assert len(ee)==8
      return F(gamma(q),prod(gamma(x) for x in edges.values()))*wheelG(ee,aa,q)
    for x in (1,2):
      arm=[(e,v) for e,v in edges.items() if x in e and v]
      if len(arm)!=3 or not any(v<0 for e,v in arm):continue
      arm.sort(key=lambda t:t[1])
      ((xy,neg),(xu,a),(xv,b))=arm
      assert neg<0<a<=b
      y,u,v=(sum(e)-x for e in (xy,xu,xv))
      m=-neg
      old={e:r for e,r in edges.items() if x not in e}
      yz,yy,zz=(tuple(sorted(e)) for e in ((y,u),(y,v),(u,v)))
      vs=sorted(set(range(5))-{x})
      oo=tuple(combinations(vs,2))
      tot=F(0)
      for j in range(m+1):
        c=a+b-q-j
        for l1 in range(m-j+1):
          for l2 in range(m-j-l1+1):
            l3=m-j-l1-l2
            p1=q-b+j+l1+l3
            p2=q-a+j+l2+l3
            aa=dict(old)
            aa[yz]=aa.get(yz,0)-l1
            aa[yy]=aa.get(yy,0)-l2
            aa[zz]=aa.get(zz,0)+c-l3
            ix=tuple(q-aa.get(e,0) for e in oo)
            assert jneg_screen(oo,ix,q)
            D0=F(((-1)**l3)*comb(m,j)*prod(q+m-j+k for k in range(j))*factorial(m-j),
                 factorial(l1)*factorial(l2)*factorial(l3))
            tot+=D0*F(gamma(c)*gamma(p1)*gamma(p2),
                         gamma(a)*gamma(b)*gamma(p1+p2))*jneg(oo,ix,q)
      return s.expand(tot)
    raise KeyError(("higher hubs",A))
@lru_cache(None)
def val_A(a,q):
 if min(a)>0:
  pa=tuple(a[A5.index(t)] for t in AP)
  return F(gamma(q),prod(gamma(x) for x in a))*prism_cheap(key(pa),q)
 return drop_A(a,q)
def poly(q,delta):
 C01,C02,C12,X0,Y0,X1,Y1,X2,Y2=s.symbols('C01 C02 C12 X0 Y0 X1 Y1 X2 Y2')
 Cs={(0,1):C01,(0,2):C02,(1,2):C12}
 X,Y=(X0,X1,X2),(Y0,Y1,Y2)
 r,t=s.symbols("r t")
 p=(t-r-1)/2
 L=[(1+X[i]-Y[i])/2 for i in range(3)]
 def cov(i,j):return X[i]-L[i]**2 if i==j else (X[i]+X[j]-Cs[tuple(sorted((i,j)))])/2-L[i]*L[j]
 D=[X[i]+r+2*p*L[i] for i in range(3)]
 @lru_cache(None)
 def wick(w):
  if not w:return s.Integer(1)
  return sum(cov(w[0],w[i])*wick(w[1:i]+w[i+1:]) for i in range(1,len(w)))
 P=0
 for u in product(*(range(x+1) for x in delta)):
  if sum(u)%2:continue
  m=sum(u)//2
  P+=prod(comb(delta[i],u[i])*D[i]**(delta[i]-u[i]) for i in range(3))*2**(2*m)*(r-p*p)**m*wick(tuple(i for i,x in enumerate(u) for _ in range(x)))/prod(2*q-1+2*j for j in range(m))
 return s.Poly(P,r,t,C01,C02,X0,Y0,X1,Y1,X2,Y2).terms()
def run(a,q):
 ba={e:q-x for e,x in zip(G6,a)}
 delta=tuple(sum(x for e,x in ba.items() if i in e)-2*q for i in range(3))
 if min(delta)<0:return
 w={i:sum(ba[j,i] for j in range(3)) for i in (3,4,5)}
 t={i:2*q-w[i]-sum(delta) for i in w}
 I=0
 for (i,j,*nu),c in poly(q,delta):
  A=tuple(ba[e]-x for e,x in zip(A5[:-1],nu))+(w[5]-q+sum(nu),)
  B=(t[5]+i+j,t[4]+sum(delta)-j,t[3]+sum(delta)-i)
  assert all(0<x<q for x in B) and sum(B)==2*q
  assert sum(A)==4*q
  K=val_A(A,q)
  I+=c*K*chain(q,B[1],B[2])
 fac=F(prod(gamma(q-x) for x in a),gamma(q))
 return delta,s.expand(I*fac)


import json
q=5
E6=tuple(combinations(range(6),2))
E5=tuple(combinations(range(5),2))
J5={"edges":[list(e) for e in E5],"values":[[[1,1,4,4,4,2,4,4,3,3],"T1",{"1":"-83/26880","z3":"-71/30240","z5":"1/168"}],[[1,1,4,4,4,3,3,3,4,3],"T1",{"1":"-5/1728","z3":"-125/12096","z5":"5/336"}],[[1,1,4,4,4,3,3,4,4,2],"T1",{"1":"37/40320","z3":"149/10080","z5":"-1/56"}],[[1,1,4,4,4,3,4,4,3,2],"T1",{"1":"-1/20160","z3":"157/10080","z5":"-1/56"}],[[1,2,3,4,3,3,4,4,3,3],"T1",{"1":"37/241920","z3":"149/60480","z5":"-1/336"}],[[1,2,3,4,3,4,3,3,4,3],"T1",{"1":"13/6720","z3":"-1/630"}],[[1,2,3,4,3,4,3,4,4,2],"T1",{"1":"251/80640","z3":"37/2880","z5":"-1/56"}],[[1,2,3,4,3,4,4,3,3,3],"T1",{"1":"-1/120960","z3":"157/60480","z5":"-1/336"}],[[1,2,3,4,3,4,4,4,2,3],"T1",{"1":"37/120960","z3":"149/30240","z5":"-1/168"}],[[1,2,3,4,3,4,4,4,3,2],"T1",{"1":"17/2520","z3":"11/1120","z5":"-1/56"}],[[1,2,3,4,4,2,4,4,3,3],"T1",{"1":"-107/120960","z3":"-263/60480","z5":"1/168"}],[[1,2,4,4,3,3,3,3,4,3],"T1",{"1":"251/120960","z3":"37/4320","z5":"-1/84"}],[[1,2,4,4,3,3,3,4,4,2],"T1",{"1":"13/4480","z3":"-1/420"}],[[1,2,4,4,3,3,4,3,3,3],"T2",{"1":"-307/725760","z3":"-1/210","z5":"1/168"}],[[1,2,4,4,3,3,4,3,4,2],"T2",{"1":"-307/362880","z3":"-1/105","z5":"1/84"}],[[1,2,4,4,3,3,4,4,2,3],"T2",{"1":"-1/25920","z3":"1/378","z5":"-1/336"}],[[1,2,4,4,3,3,4,4,3,2],"T2",{"1":"-79/60480","z3":"1/160","z5":"-1/168"}],[[1,2,4,4,3,3,4,4,4,1],"T2",{"1":"-1/8640","z3":"1/126","z5":"-1/112"}],[[1,2,4,4,3,4,4,2,3,3],"T1",{"1":"71/16128","z3":"713/60480","z5":"-1/56"}],[[1,2,4,4,3,4,4,2,4,2],"T2",{"1":"-1/12960","z3":"1/189","z5":"-1/168"}],[[1,2,4,4,3,4,4,3,3,2],"T2",{"1":"-79/60480","z3":"1/160","z5":"-1/168"}],[[1,2,4,4,3,4,4,3,4,1],"T2",{"1":"-307/120960","z3":"-1/35","z5":"1/28"}],[[1,2,4,4,4,2,4,3,3,3],"G",{"1":"167/362880","z3":"43/1890","z5":"-3/112"}],[[1,2,4,4,4,2,4,4,2,3],"T2",{"1":"863/241920","z3":"-19/1440","z5":"1/84"}],[[1,2,4,4,4,3,3,2,4,3],"T2",{"1":"-517/362880","z3":"-41/30240","z5":"1/336"}],[[1,2,4,4,4,3,3,3,3,3],"T2",{"1":"313/120960","z3":"-19/4032","z5":"1/336"}],[[1,2,4,4,4,3,3,3,4,2],"T2",{"1":"-55/24192","z3":"71/10080","z5":"-1/168"}],[[1,2,4,4,4,3,3,4,4,1],"T2",{"1":"3989/362880","z3":"-5/432","z5":"1/336"}],[[1,2,4,4,4,3,4,2,3,3],"T2",{"1":"-517/362880","z3":"-41/30240","z5":"1/336"}],[[1,2,4,4,4,3,4,3,2,3],"T2",{"1":"-55/24192","z3":"71/10080","z5":"-1/168"}],[[1,2,4,4,4,3,4,3,3,2],"T2",{"1":"313/60480","z3":"-19/2016","z5":"1/168"}],[[1,2,4,4,4,3,4,4,1,3],"T2",{"1":"3989/362880","z3":"-5/432","z5":"1/336"}],[[1,2,4,4,4,3,4,4,2,2],"T2",{"1":"-55/12096","z3":"71/5040","z5":"-1/84"}],[[1,2,4,4,4,3,4,4,3,1],"T2",{"1":"-517/120960","z3":"-41/10080","z5":"1/112"}],[[1,2,4,4,4,4,4,2,3,2],"T2",{"1":"863/241920","z3":"-19/1440","z5":"1/84"}],[[1,2,4,4,4,4,4,3,3,1],"G",{"1":"167/120960","z3":"43/630","z5":"-9/112"}],[[1,3,3,4,3,3,4,3,3,3],"T2",{"1":"-223/362880","z3":"-31/15120","z5":"1/336"}],[[1,3,3,4,3,3,4,4,2,3],"T2",{"1":"-223/241920","z3":"-31/10080","z5":"1/224"}],[[1,3,3,4,3,4,3,2,4,3],"T2",{"1":"-179/181440","z3":"2/945","z5":"-1/672"}],[[1,3,3,4,3,4,3,3,3,3],"T2",{"1":"19/48384","z3":"97/20160","z5":"-1/168"}],[[1,3,3,4,3,4,3,3,4,2],"T2",{"1":"-451/241920","z3":"-61/4032","z5":"13/672"}],[[1,3,3,4,3,4,3,4,4,1],"T2",{"1":"-983/181440","z3":"-1/540","z5":"5/672"}],[[1,3,3,4,3,4,4,2,3,3],"T2",{"1":"-179/181440","z3":"2/945","z5":"-1/672"}],[[1,3,3,4,3,4,4,3,2,3],"T2",{"1":"-451/241920","z3":"-61/4032","z5":"13/672"}],[[1,3,3,4,3,4,4,3,3,2],"T2",{"1":"19/24192","z3":"97/10080","z5":"-1/84"}],[[1,3,3,4,3,4,4,4,1,3],"T2",{"1":"-983/181440","z3":"-1/540","z5":"5/672"}],[[1,3,3,4,3,4,4,4,2,2],"T2",{"1":"-451/120960","z3":"-61/2016","z5":"13/336"}],[[1,3,3,4,3,4,4,4,3,1],"T2",{"1":"-179/60480","z3":"2/315","z5":"-1/224"}],[[1,3,4,4,3,4,4,2,3,2],"T2",{"1":"-223/120960","z3":"-31/5040","z5":"1/112"}],[[1,3,4,4,3,4,4,3,3,1],"T2",{"1":"-223/60480","z3":"-31/2520","z5":"1/56"}],[[1,3,4,4,4,3,4,2,2,3],"T2",{"1":"-451/120960","z3":"-61/2016","z5":"13/336"}],[[1,3,4,4,4,3,4,3,2,2],"T2",{"1":"19/12096","z3":"97/5040","z5":"-1/42"}],[[1,3,4,4,4,4,4,2,2,2],"T2",{"1":"-79/30240","z3":"1/80","z5":"-1/84"}],[[2,2,2,4,2,4,3,4,4,3],"T1",{"1":"251/120960","z3":"37/4320","z5":"-1/84"}],[[2,2,3,3,2,3,4,4,4,3],"T1",{"1":"17/7560","z3":"11/3360","z5":"-1/168"}],[[2,2,3,3,2,4,4,4,4,2],"T1",{"1":"271/20160","z3":"79/1680","z5":"-17/252"}],[[2,2,3,4,2,3,4,4,3,3],"T2",{"1":"-79/181440","z3":"1/480","z5":"-1/504"}],[[2,2,3,4,2,3,4,4,4,2],"T2",{"1":"-79/90720","z3":"1/240","z5":"-1/252"}],[[2,2,3,4,2,4,3,4,4,2],"T2",{"1":"-269/120960","z3":"-19/1120","z5":"11/504"}],[[2,2,3,4,3,2,4,4,3,3],"T2",{"1":"-223/362880","z3":"-31/15120","z5":"1/336"}],[[2,2,3,4,3,3,3,3,4,3],"T2",{"1":"19/72576","z3":"97/30240","z5":"-1/252"}],[[2,2,3,4,3,3,3,4,3,3],"T2",{"1":"-541/241920","z3":"-17/1680","z5":"1/72"}],[[2,2,3,4,3,3,3,4,4,2],"T2",{"1":"19/48384","z3":"97/20160","z5":"-1/168"}],[[2,2,3,4,3,3,4,4,2,3],"T2",{"1":"19/48384","z3":"97/20160","z5":"-1/168"}],[[2,2,3,4,3,3,4,4,3,2],"T2",{"1":"-541/120960","z3":"-17/840","z5":"1/36"}],[[2,2,3,4,3,4,2,4,3,3],"T2",{"1":"-451/362880","z3":"-61/6048","z5":"13/1008"}],[[2,2,3,4,3,4,2,4,4,2],"T2",{"1":"-61/8640","z3":"-11/672","z5":"13/504"}],[[2,2,3,4,3,4,3,4,3,2],"G",{"1":"19/6048","z3":"9/224","z5":"-25/504"}],[[2,2,3,4,4,2,4,3,3,3],"T2",{"1":"-451/362880","z3":"-61/6048","z5":"13/1008"}],[[2,2,3,4,4,2,4,4,2,3],"T2",{"1":"19/24192","z3":"97/10080","z5":"-1/84"}],[[2,2,3,4,4,2,4,4,3,2],"T2",{"1":"-61/8640","z3":"-11/672","z5":"13/504"}],[[2,2,4,4,3,3,3,3,3,3],"G",{"1":"19/12096","z3":"9/448","z5":"-25/1008"}],[[2,2,4,4,3,3,3,3,4,2],"T2",{"1":"-541/120960","z3":"-17/840","z5":"1/36"}]]}
assert [list(z) for z in E5]==J5["edges"]
per5=[]
for P in permutations(range(5)):
    per5.append([E5.index(tuple(sorted((P[i],P[j])))) for i,j in E5])
def canon5(a):return min(tuple(a[i] for i in P) for P in per5)
def into(r):return sum(F(v)*(s.Symbol(k) if k!="1" else 1) for k,v in r.items())
class TT(dict):
 def __getitem__(self,key):
    used.add(key)
    return super().__getitem__(key)
used=set()
T5=TT({tuple(a):into(v) for a,_,v in J5["values"]})
assert all(a==canon5(a) for a in T5)
R6=rows(E6)
def fsearch(balanced):
  lhs=(3,3,2) if balanced else (3,3,3)
  delta=(0,0,0) if balanced else (1,0,0)
  rowtot=(4,5,5) if balanced else (5,4,4)
  right={(3,4):1,(3,5):1,(4,5):1}
  for rr in product(*(tuple(powers(3,n,4)) for n in rowtot)):
    t=dict(zip(((0,1),(0,2),(1,2)),lhs))|right|{(v,k):rr[v][k-3] for v in range(3) for k in (3,4,5)}
    ix=tuple(q-t[e] for e in E6)
    if valid(R6,ix,q):
      assert tuple(sum(t[e] for e in E6 if v in e)-2*q for v in range(3))==delta
      return t,ix,delta
  raise ValueError("none")
def eval_complete(t,ix):
  q=5
  for pa in permutations((3,4,5)):
    perm=dict(zip((3,4,5),pa))
    bb={e:t[tuple(sorted(perm.get(v,v) for v in e))] for e in E6}
    W5=sum(bb[e] for e in E6 if 5 in e)
    BR=sum(bb[e] for e in E6 if min(e)>=3)
    w5=W5-bb[3,5]-bb[4,5]
    ib=tuple(bb[e] for e in E5[:-1])+(w5+BR-q,)
    obs=T5[canon5(tuple(q-b for b in ib))]
    tb=(2*q-W5,2*q-sum(bb[e] for e in E6 if 4 in e),2*q-sum(bb[e] for e in E6 if 3 in e))
    B=chain(q,tb[1],tb[2])
    f=F(prod(gamma(b) for b in bb.values()),prod(gamma(b) for b in ib))
    print("K6 independent anchor",pa,ib,tb,s.expand(f*obs*B),flush=True)

def k6_calc(bb,de):
  BR=sum(bb[e] for e in E6 if min(e)>=3)
  W={i:sum(bb[e] for e in E6 if i in e) for i in (3,4,5)}
  w5=W[5]-bb[3,5]-bb[4,5]
  tau={i:2*q-W[i]-sum(de) for i in W}
  result=0
  for (i,j,c01,c02,x0,y0,x1,y1,x2,y2),coeff in poly(q,de):
    nu={(0,1):c01,(0,2):c02,(0,3):x0,(0,4):y0,(1,2):0,(1,3):x1,(1,4):y1,(2,3):x2,(2,4):y2}
    ib=tuple(bb[e]-nu[e] for e in E5[:-1])+(w5+BR-q+sum(nu.values()),)
    tb=(tau[5]+i+j,tau[4]+sum(de)-j,tau[3]+sum(de)-i)
    if min(ib)>0:
       J=F(gamma(q),prod(gamma(b) for b in ib))*T5[canon5(tuple(q-b for b in ib))]
    else:
       z0,z1=next(e for e,v in zip(E5,ib) if not v)
       cc=[k for k in range(5) if k not in (z0,z1)]
       f={0:cc[0],1:z0,2:z1,3:cc[1],4:cc[2]}
       aa=tuple(ib[E5.index(tuple(sorted((f[u],f[v]))))] for u,v in A5)
       J=val_A(aa,q)
    result+=coeff*J*chain(q,tb[1],tb[2])
  return s.expand(F(prod(gamma(b) for b in bb.values()),gamma(q))*result)


ind=tuple((q*(m-1),tuple(i for i,(u,v) in enumerate(E6) if u in face and v in face)) for m in range(2,6) for face in combinations(range(6),m))
def conv(beta):
 return all(sum(beta[i] for i in ei)<t for t,ei in ind)
left=((0,1),(0,2),(1,2))
right=((3,4),(3,5),(4,5))
PP=list(product(permutations((0,1,2)),permutations((3,4,5))))
maps=[[E6.index(tuple(sorted((f[x],f[y])))) for x,y in E6] for a,b in PP for f in (a+b,)]
W={}
label=Counter()
for lb,rb in [(8,3),(9,3),(9,4)]:
 for lhs in powers(3,lb,4):
  for rhs in powers(3,rb,4):
   for de in powers(3,lb-rb-q+3,lb-rb-q+1):
    de=tuple(v-1 for v in de)
    rowtot=tuple(2*q+de[v]-sum(a for e,a in zip(left,lhs) if v in e) for v in range(3))
    for rr in product(*(tuple(powers(3,n,4)) for n in rowtot)):
      t=dict(zip(left,lhs))|dict(zip(right,rhs))|{(v,k):rr[v][k-3] for v in range(3) for k in (3,4,5)}
      beta=tuple(t[e] for e in E6)
      if not conv(beta):continue
      rep=min(tuple(beta[i] for i in sg) for sg in maps)
      W[rep]=tuple(sum(rep[E6.index(e)] for e in E6 if v in e)-2*q for v in range(3))
      label[lb,rb]+=1
print("labelled census",sum(label.values()),sorted(label.items()),"orbits",len(W),flush=True)
done=Counter()
unsolved={}
bank=[]
anchor_hist=Counter()
for beta,de in sorted(W.items()):
 t=dict(zip(E6,beta))
 S=set()
 anchors=set()
 unknown=set()
 for pa in permutations((3,4,5)):
    perm=dict(zip((3,4,5),pa))
    bb={e:t[tuple(sorted(perm.get(v,v) for v in e))] for e in E6}
    try:
      S.add(k6_calc(bb,de));anchors.add(pa[2])
    except KeyError as e:unknown.add(e.args[0])
 assert len(S)<=1,(beta,de,S)
 done[sum(de),bool(S)]+=1
 if not S:unsolved[beta]=sorted(unknown)
 else:
  r=next(iter(S)); anchor_hist[sum(de),len(anchors)]+=1
  bank.append([list(q-b for b in beta),list(de),sorted(anchors),[str(c) for c in (r.subs({z3:0,z5:0}),r.coeff(z3),r.coeff(z5))]])
print("exact covered",sorted(done.items()),"unsolved",unsolved,flush=True)

assert not unsolved and len(bank)==42
assert sum(label.values())==1071
assert done==Counter({(0,True):28,(1,True):14})
assert all(valid(R6,tuple(row[0]),q) for row in bank)
print("distinct inversion anchors",sorted(anchor_hist.items()),flush=True)
assert bank==[[[4,2,4,4,1,1,3,3,4,4,4,4,4,4,4],[0,0,0],[3,4,5],["3989/6531840","-5/7776","1/6048"]],[[4,2,4,3,2,1,3,4,3,4,4,4,4,4,4],[0,0,0],[3,4,5],["-517/6531840","-41/544320","1/6048"]],[[4,2,4,3,2,1,3,3,4,4,4,4,4,4,4],[0,0,0],[3,4,5],["-55/580608","71/241920","-1/4032"]],[[4,2,4,3,2,1,2,4,4,4,4,4,4,4,4],[0,0,0],[3,4,5],["863/5806080","-19/34560","1/2016"]],[[4,2,3,3,3,1,4,4,2,4,4,4,4,4,4],[0,0,0],[3,4,5],["167/6531840","43/34020","-1/672"]],[[4,2,3,3,3,1,4,3,3,4,4,4,4,4,4],[0,0,0],[3,4,5],["313/2903040","-19/96768","1/8064"]],[[4,1,4,4,2,1,3,3,4,4,4,4,4,4,4],[0,0,1],[3,4,5],["-461/2903040","163/2177280","1/12096"]],[[4,1,4,3,3,1,3,4,3,4,4,4,4,4,4],[0,0,1],[3,4,5],["-1403/8709120","-2029/4354560","17/24192"]],[[3,3,4,4,1,1,4,3,4,3,4,4,4,4,4],[0,0,0],[3,4,5],["-983/3265920","-1/9720","5/12096"]],[[3,3,4,3,2,1,4,4,3,3,4,4,4,4,4],[0,0,0],[3,4,5],["-179/3265920","1/8505","-1/12096"]],[[3,3,4,3,2,1,4,3,4,3,4,4,4,4,4],[0,0,0],[3,4,5],["-451/5806080","-61/96768","13/16128"]],[[3,3,4,3,2,1,3,4,4,3,4,4,4,4,4],[0,0,0],[3,4,5],["-223/5806080","-31/241920","1/5376"]],[[3,3,3,3,3,1,4,4,3,4,4,3,4,4,4],[0,0,0],[3,4,5],["-223/6531840","-31/272160","1/6048"]],[[3,3,3,3,3,1,4,4,3,4,3,4,4,4,4],[0,0,0],[3,4,5],["19/1161216","97/483840","-1/4032"]],[[3,2,4,4,2,2,4,3,3,3,4,4,4,4,4],[0,0,0],[3,4,5],["-451/6531840","-61/108864","13/18144"]],[[3,2,4,4,2,2,4,2,4,3,4,4,4,4,4],[0,0,0],[3,4,5],["-61/207360","-11/16128","13/12096"]],[[3,2,4,4,2,2,3,3,4,4,4,3,4,4,4],[0,0,0],[3,4,5],["-223/6531840","-31/272160","1/6048"]],[[3,2,4,4,2,2,3,3,4,4,3,4,4,4,4],[0,0,0],[3,4,5],["19/1161216","97/483840","-1/4032"]],[[3,2,4,4,2,1,4,3,4,4,4,4,4,3,4],[0,0,0],[3,4,5],["-1/466560","1/6804","-1/6048"]],[[3,2,4,4,2,1,4,3,4,4,4,4,3,4,4],[0,0,0],[3,4,5],["-1/622080","1/9072","-1/8064"]],[[3,2,4,4,2,1,4,3,4,3,4,4,4,4,4],[0,0,1],[3,4,5],["2647/52254720","1693/4354560","-1/2016"]],[[3,2,4,4,2,1,3,3,4,4,4,4,4,4,4],[0,1,0],[3,4,5],["997/26127360","31/272160","-1/6048"]],[[3,2,4,3,3,2,4,3,3,3,4,4,4,4,4],[0,0,0],[3,4,5],["19/290304","3/3584","-25/24192"]],[[3,2,4,3,3,2,3,4,3,4,4,3,4,4,4],[0,0,0],[3,4,5],["19/1306368","97/544320","-1/4536"]],[[3,2,4,3,3,2,3,4,3,4,3,4,4,4,4],[0,0,0],[3,4,5],["-541/5806080","-17/40320","1/1728"]],[[3,2,4,3,3,1,4,4,3,4,4,4,4,3,4],[0,0,0],[3,4,5],["-307/13063680","-1/3780","1/3024"]],[[3,2,4,3,3,1,4,4,3,4,4,4,3,4,4],[0,0,0],[3,4,5],["-307/17418240","-1/5040","1/4032"]],[[3,2,4,3,3,1,4,4,3,3,4,4,4,4,4],[0,0,1],[5],["911/26127360","1/124416","-1/24192"]],[[3,2,4,3,3,1,3,4,4,4,4,4,4,4,3],[0,0,0],[3,4,5],["-79/2903040","1/7680","-1/8064"]],[[3,2,4,3,3,1,3,4,4,4,4,4,4,3,4],[0,0,0],[3,4,5],["-79/2903040","1/7680","-1/8064"]],[[3,2,4,3,3,1,3,4,4,4,4,3,4,4,4],[0,0,1],[3,4,5],["43/967680","311/4354560","-1/8064"]],[[3,2,4,3,3,1,3,4,4,3,4,4,4,4,4],[0,0,1],[3,4,5],["-1/1741824","157/870912","-5/24192"]],[[3,2,4,3,3,1,3,4,3,4,4,4,4,4,4],[0,1,0],[3,4,5],["481/13063680","649/4354560","-5/24192"]],[[3,2,4,3,3,1,2,4,4,4,4,4,4,4,4],[0,1,0],[3,4,5],["-293/4354560","-337/2177280","1/4032"]],[[3,2,4,3,2,1,3,4,4,4,4,4,4,4,4],[1,0,0],[3,4,5],["2693/26127360","59/120960","-1/1512"]],[[3,2,3,3,3,1,4,4,3,4,4,4,4,4,4],[1,0,0],[3,4,5],["-851/26127360","-107/483840","1/3456"]],[[2,2,4,4,3,2,4,4,3,4,3,4,4,3,4],[0,0,0],[3,4,5],["-79/3265920","1/8640","-1/9072"]],[[2,2,4,4,3,2,4,4,3,4,3,4,3,4,4],[0,0,0],[3,4,5],["-79/4354560","1/11520","-1/12096"]],[[2,2,4,4,3,2,4,4,3,3,3,4,4,4,4],[0,0,1],[5],["1807/26127360","107/241920","-1/1728"]],[[2,2,4,4,3,2,4,3,4,3,4,4,4,4,3],[0,0,0],[3,4,5],["-269/5806080","-19/53760","11/24192"]],[[2,2,4,4,3,2,4,3,4,3,4,3,4,4,4],[0,0,1],[4],["365/10450944","1/32256","-5/72576"]],[[2,2,4,4,3,2,4,3,4,2,4,4,4,4,4],[0,0,1],[3,4,5],["7/82944","523/2177280","-13/36288"]]]
print("Exact 42-row coefficient bank verification passed.",flush=True)
assert len(used)==73

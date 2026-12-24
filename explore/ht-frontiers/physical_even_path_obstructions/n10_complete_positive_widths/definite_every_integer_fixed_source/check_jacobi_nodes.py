import sys, json, hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb, lcm, factorial, prod
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="b73f34aad4abf71d75c3227a1b438611badb519ae326ecec87bf0b42dbc1cceb"
rows=json.loads(raw); B=1<<400; eps=F(1,1<<52)
def poly(n):
    return [F((-1)**(n+j)*comb(n,j))*prod(F(2*n+3+2*k,2) for k in range(j))/factorial(j) for j in range(n+1)]
def prep(c):
    d=lcm(*[x.denominator for x in c])
    return [int(x*d) for x in c],d,sum(j*abs(x) for j,x in enumerate(c))
def ev(p,x,D):
    c,d,_=p
    v=c[-1]; powD=D
    for z in c[-2::-1]:
        v=v*x+z*powD
        powD*=D
    return F(v,d*(powD//D))
def enclosure(p,lo,hi):
    v=ev(p,lo+hi,2*B); w=F(hi-lo,2*B)*p[2]
    return v-w,v+w
for n in (90,95,110):
    N=poly(n); P=poly(n-1)
    pn=prep(N); pp=prep(P)
    pd=prep([j*N[j] for j in range(1,n+1)])
    K=F(2,4*(n-1)+3)*N[-1]/P[-1]
    prev=0
    assert len(rows[str(n)])==n
    for row in rows[str(n)]:
        lo,hi=map(int,(row['lo'],row['hi']))
        assert prev<lo<hi<B and hi-lo==3 and ev(pn,lo,B)*ev(pn,hi,B)<0
        prev=hi
        products=[v*w for v in enclosure(pd,lo,hi) for w in enclosure(pp,lo,hi)]
        assert min(products)>0
        Wlo,Whi=K/max(products),K/min(products)
        for x,l,h in [(row['w'],Wlo,Whi),(row['u'],F(lo,B),F(hi,B)),(row['v'],F(B-hi,B),F(B-lo,B))]:
            assert 0<l<h and h*(1-eps)<=F(x)<=l*(1+eps)
    print(n,"all independent root bracket, u/v dyadic, and CD weight checks passed")

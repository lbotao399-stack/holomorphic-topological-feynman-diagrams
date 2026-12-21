
import sympy as s
from itertools import combinations
from functools import lru_cache
x,y,h=s.symbols('x y h'); K=s.QQ.frac_field(h); hh=K.gens[0]
PP=lambda q:s.Poly(q,x,domain=K)
d=(1,2,3); A=PP((x-d[0])*(x-d[1])); P=PP(s.prod(x-ai for ai in d)); D=PP(x*x-h); f=P*D
ld=s.invert(P*D.diff(),D)
@lru_cache(None)
def reduce(N,m):
 for j in range(m,0,-1):
  V=((N*ld).rem(D)).mul_ground(1/(s.Rational(1,2)-j))
  N=(N-((V.diff()*D+(V*D.diff()).mul_ground(s.Rational(1,2)-j))*P+(V*D*P.diff()).mul_ground(s.Rational(1,2)))).exquo(D)
 while N.degree()>3:
  B=PP(x**(N.degree()-4)); r=B.diff()*f+(B*f.diff()).mul_ground(s.Rational(1,2))
  N-=r.mul_ground(N.LC()/r.LC())
 return [K.from_sympy(N.nth(j)) for j in range(4)]
G=[reduce(PP(x**j/2),1) for j in range(4)]
pairs=list(combinations(range(4),2)); S=[[K.zero]*6 for i in range(6)]
for a,(i,j) in enumerate(pairs):
 for c in range(4):
  for l,r,v in [(c,j,G[i][c]),(i,c,G[j][c])]:
   if l!=r:S[a][pairs.index(tuple(sorted((l,r))))]+=v if l<r else -v
e1=sum(d);e2=sum(i*j for i,j in combinations(d,2));e3=s.prod(d)
T=(h+e2)*(x*y+h)-(h*e1+e3)*(x+y)
U=(h*e1+e3)*(x*y+h)-(h*h+h*e2)*(x+y)
dd=s.prod(h-ai**2 for ai in d)
Scl=-(h-d[0]**2)*(h-d[1]**2)*(h-d[2]**2)**2/(
 s.prod(d[0]-ai for ai in d[1:])*s.prod(d[1]-d[i] for i in [0,2]))
rows=[K.zero]*6
rv=lambda i,m:reduce(PP(x**i)*A,m)
for m,F in [(3,5*h*U*T*T/dd**2),(2,-U/dd-2*h*U*T/dd**2),(1,-h*U/(3*dd**2))]:
 for (a,b),coef in s.Poly(F,x,y).terms():
  va=rv(a,m);vb=rv(b+1,m)
  vc=rv(a+1,m);vd=rv(b,m)
  fac=K.from_sympy(s.cancel(Scl*coef))
  for i,(c,e) in enumerate(pairs):
   rows[i]+=fac*(va[c]*vb[e]-vc[c]*vd[e])
 print('assembled denominator order',m,flush=True)
print('row at h=16', [v.as_expr().subs(h,16) for v in rows],flush=True)
import numpy as np
import sys
from math import comb
p,h0=tuple(map(int,sys.argv[3:])) if len(sys.argv)>3 else (65521,16)
assert s.isprime(p) and 17*17*(p-1)**2 < 2**63
N=17
def cmod(x):return int(x.p)*pow(int(x.q)%p,-1,p)%p
def conv(a,b):
 return np.convolve(a,b)[:N]%p
def jet(v):
 nu,de=s.fraction(v.as_expr())
 def pol(q):
  ret=np.zeros(N,dtype=np.int64)
  for (n,),c in s.Poly(q,h).terms():
   cc=cmod(c)
   for j in range(min(N,n+1)):
    ret[j]+=cc*comb(n,j)*pow(h0,n-j,p)%p
  return ret%p
 u,d=map(pol,(nu,de))
 r=np.zeros(N,dtype=np.int64);di=pow(int(d[0]),-1,p)
 for j in range(N):
  r[j]=(u[j]-d[1:j+1]@r[j-1::-1] if j else u[0])*di%p
 return r
a=np.array([jet(v) for v in rows]).T
B=np.array([[jet(v) for v in row] for row in S]).transpose((2,0,1))
ans=[a[0]]
for j in range(16):
 m=len(a)-1
 a=np.array([(i+1)*a[i+1]+sum(a[k]@B[i-k] for k in range(i+1)) for i in range(m)])%p
 ans.append(a[0])
print('ALGROW',np.array(ans,dtype=np.int64).tolist(),flush=True)

import zlib,base64,sys,hashlib,json
from pathlib import Path
blob=zlib.decompress(base64.b64decode(Path(sys.argv[1]).read_text()));assert hashlib.sha256(blob).hexdigest()=='9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2'
data=json.loads(blob);Ge=[[s.sympify(v[0],locals={'h':h})/s.sympify(v[1],locals={'h':h}) for v in row] for row in data]
qb=zlib.decompress(base64.b64decode(Path(sys.argv[2]).read_text()));assert hashlib.sha256(qb).hexdigest()=='4b2ff3bb7f67b4a5893dab0bc54ea649dac853786f440ac98c2dd069b6c34fcb';qe=s.sympify(qb.decode(),locals={'h':h})
T=np.array([[jet(K.from_sympy(s.cancel(v))) for v in row] for row in Ge]).transpose((2,0,1))
q=np.array([jet(K.from_sympy(v)) for v in qe]).T
ee=[q[0]]
for step in range(16):
 q=np.array([(i+1)*q[i+1]+sum(q[k]@T[i-k] for k in range(i+1)) for i in range(len(q)-1)])%p
 ee.append(q[0])
direct=np.hstack((np.array(ans),np.array(ee)));det=1
for j in range(17):
 i=next(i for i in range(j,17) if direct[i,j])
 if i!=j: direct[[i,j]]=direct[[j,i]];det=-det
 a=int(direct[j,j]);det=det*a%p
 direct[j+1:]=(direct[j+1:]-direct[j+1:,j,None]*(direct[j]*pow(a,-1,p)%p))%p
print('Ambient direct chart determinant',det,flush=True)


assert det != 0
if (p,h0)==(65521,16):assert det==53111
if (p,h0)==(524287,19):assert det==257484

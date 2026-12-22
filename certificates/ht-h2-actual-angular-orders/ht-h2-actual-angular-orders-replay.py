"""Portable full-T H2 moving-edge witness; reads only a literal TSV."""
import hashlib,sys
from functools import lru_cache
from math import comb
from collections import Counter,defaultdict
from sympy.polys.domains import QQ_I as G
from pathlib import Path
@lru_cache(None)
def ipow(j):
 if j==1:return (),G.one
 if j<=0:return tuple((G(comb(-j,h),0)/(2*h+1),-h,0) for h in range(-j+1)),G.zero
 a,b=ipow(j-1);r=j-1
 return ((G(1,0)/(2*r),r,-r),*((G(2*j-3,0)/(2*j-2)*x,i,m) for x,i,m in a)),G(2*j-3,0)/(2*j-2)*b
@lru_cache(None)
def ch(k,l,A,B):
 T=A+B+A*B;BB=1+B;CC=1+A
 al=G(3,0)/2+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 M,N=k+1,l+1
 a=b=G.zero
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h
   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)
   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5
 return a,b

from sympy.polys.rings import ring
R,x,z=ring('x,z',G)
a=G(0,1); b=G(-3,-3)/4; t=G.one/3
P,Q=R.zero,R.zero
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='dac7b099d726798ff9c7ef2d8dab72af7766b6bb8768deb06c574ba3eb55128b'
assert len(raw.splitlines())==49
for line in raw.decode('ascii').splitlines()[1:]:
 i,j,k,l,m,n,p,q,r,s,c=map(int,line.split())
 assert q==0
 h=c*(a*x)**i*(b*t)**j*z**k*a**l*(b*(1-t))**m*(b*t*(a*x+z))**p
 A,B=ch(r,s,a,b); P+=h*A; Q+=h*B
print(P,Q)
print(P.evaluate([(x,G.one),(z,G.one)]),Q.evaluate([(x,G.one),(z,G.one)]))
p=P.evaluate([(x,G.one),(z,G.one)])
q=Q.evaluate([(x,G.one),(z,G.one)])
print(-p/q)
assert p==G(-22241,0)/738017280-G(0,22189)/246005760
assert q==-G.one/212992+G(0,79)/638976
assert -p/q==G(173069,0)/240625-G(0,195674)/721875
import hashlib
full=Path(sys.argv[2]).read_bytes()
assert hashlib.sha256(full).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
rows=[tuple(map(int,line.split())) for line in full.decode().splitlines()[1:]]
assert len(rows)==15842 and min(i+k+p for i,j,k,l,m,n,p,q,r,s,c in rows)==5
import sympy as S
A,E,x,y,z=S.symbols('A E x y z',positive=True)
a=S.I*A; b=-S.I*(A+E)/(1+S.I*A); t=E/(A+E)
V=a*b*(1-x)*(1-y)+a*(1-x)*(1-z)+b*(1-y)*(1-z)
assert S.simplify(S.re(V)-A*(A+E)*(1-y)*(z-x)/(1+A**2))==0
assert S.simplify(V.subs(z,x)-S.I*(1-x)*((A+E)*(y-t)-A*x))==0
print("PASS: actual edge geometry, both row hashes, transverse support, and nonzero anchor coefficients")

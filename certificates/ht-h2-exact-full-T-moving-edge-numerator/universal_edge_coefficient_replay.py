from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sympy as S
from pathlib import Path
import sys,hashlib
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='dac7b099d726798ff9c7ef2d8dab72af7766b6bb8768deb06c574ba3eb55128b'
rows=[tuple(map(int,line.split())) for line in raw.decode('ascii').splitlines()[1:]]
assert len(rows)==48 and all(i+k+p+q==6 for i,j,k,l,m,n,p,q,r,s,c in rows)
expected=sorted((0,4,2+ell,3,m,7-m,4-ell,0,4,ell,6*comb(2,ell)) for ell in range(3) for m in (2,3))
assert sorted(v for v in rows if v[0]==0)==expected
a,C=S.symbols("a C")
assert S.cancel(a**3*((-a/C)**2+(-a/C)**3)-a**5/C**3).subs(C,1+a).cancel()==0
T=S.symbols('T')
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1
 return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b
A=B=0
for ell in range(3):
 k=4;N=ell+1;M=5
 al=F(11,2);be=1/al/(al+1)
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   R,Q=ipow(7-M-j);c=6*comb(2,ell)*z0*comb(N+h,j)*(-1)**(N+h-j)
   for x,i,m in R:A+=c*x*T**(12+h+i)*(1+T)**(ell+1+m)
   if Q:B+=c*Q*T**(12+h)*(1+T)**(ell+1)
assert S.cancel(A-256*T**11*(1+T)/15015)==0
assert S.cancel(B)==0
print('PASS: general compact z^6 rational jet 256*a^5*T^11*(1+T)/(15015*(1+a)^7); Euler master zero')

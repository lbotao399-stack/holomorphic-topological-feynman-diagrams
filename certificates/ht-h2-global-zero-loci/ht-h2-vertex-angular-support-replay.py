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

raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
rows=[tuple(map(int,l.split())) for l in raw.decode('ascii').splitlines()[1:]]
assert len(rows)==15842
assert min(i+j+k+2*p for i,j,k,l,m,n,p,q,r,s,c in rows)==9
C=[(j+k+p,i+k+p,i+j+p) for i,j,k,l,m,n,p,q,r,s,c in rows]
assert tuple(map(min,zip(*C)))==(5,5,5)
assert tuple(sum(x==5 for x in v) for v in zip(*C))==(494,494,3689)
a=G(0,1); b=G(-3,-3)/4; h=G(2,0)/3; T=G(0,-1)/2
P=Q=G.zero
count=0
for i,j,k,l,m,n,p,q,r,s,c in rows:
 if i+j+k+2*p!=9:continue
 count+=1
 assert p==0
 R,S=ch(r,s,a,b)
 C=c*a**(i+l)*(b*h)**j*b**m*T**q
 P+=C*R;Q+=C*S
assert count==332
assert P==G(1873,0)/737280-G(0,7673)/5160960
assert Q==G(-6799,1957)/1720320
print("PASS: vertex radial/axis support and degree-nine interior-ray rational/master coefficients")

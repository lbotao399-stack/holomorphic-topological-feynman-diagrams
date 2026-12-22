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
R,s,W,r=ring('s,W,r',G); I=G(0,1)
a=I;b=G(-3,-3)/4;t=G.one/3;C=G(3,0)/2;T=-I/2
q=(1+s)/2; z=(1-s)/2
X=r*q; Z=r*z
# V = T +(a-T)y + terms from x,z; construct its h-independent linear coefficient.
def form(x,y,z):return a*b*x*y+a*x*z+b*y*z
Vbase=form(1-X,1-t,1-Z)
v0=R.from_dict({(i,j,0):c for (i,j,k),c in Vbase.items() if k==1})
h=(W-v0)/(I*C);Y=t+r*h
U=form(X,Y,Z);V=form(1-X,1-Y,1-Z)
def cut(P,m):return R.from_dict({e:c for e,c in P.items() if e[2]<=m})
def cf(P,m):return R.from_dict({(i,j,0):c for (i,j,k),c in P.items() if k==m})
assert cf(V,1)==W
u1,u2=cf(U,1),cf(U,2); v2=cf(V,2)
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
rows=[tuple(map(int,l.split())) for l in raw.decode().splitlines()[1:]]
terms=[a*q,b*Y,z,a*(1-X),b*(1-Y),1-Z,u1+r*u2,W+r*v2]
pw={}
def power(j,k):
 key=(j,k)
 if key not in pw:pw[key]=R.one if k==0 else cut(terms[j]*power(j,k-1),2)
 return pw[key]
Ns=[[R.zero]*3 for _ in range(2)]
for i,j,k,l,m,n,p,q,r0,s0,coef in rows:
 d=i+k+p+q
 if d>8:continue
 M=R.one
 for jj,kk in enumerate((i,j,k,l,m,n,p,q)):M=cut(M*power(jj,kk),8-d)
 for A,chan in zip(ch(r0,s0,a,b),Ns):
  for idx in range(d,9):chan[idx-6]+=coef*A*cf(M,idx-d)
B=G(11,0)/2
w=(1-I)/2
results=[]
for N6,N7,N8 in Ns:
 F=N8*u1**2*W**2-B*N7*(u2*u1*W**2+v2*u1**2*W)
 F+=N6*(G(143,0)/8*(u2**2*W**2+v2**2*u1**2)+B**2*u2*v2*u1*W)
 assert max(n+k for n,k,r0 in F)<=12
 total=G.zero
 for (n,k,r0),co in F.items():
  mu=G(2*k-13,0)/2
  # jump factor includes 1/2 for dq=ds/2; omitted common (1/2)^(-13/2) and U1 const.
  jump=(-1)**k/(C*mu*2**k)
  for j in range(13-k-n):
   total+=co*jump*comb(12-k-n,j)*(-I)**j*w**(k+n+j)/(G(2*(k+n+j)-11,0)/2)
 results.append(total)
assert results == [G(-4003672021,2104411913)/17139949476249600,
                   G(60062521,0)/173130802790400-G(0,107968249)/5713316492083200]
for value in results: print(value)
print("PASS: actual horizontal-slit anchor residue has nonzero Euler-master coefficient")

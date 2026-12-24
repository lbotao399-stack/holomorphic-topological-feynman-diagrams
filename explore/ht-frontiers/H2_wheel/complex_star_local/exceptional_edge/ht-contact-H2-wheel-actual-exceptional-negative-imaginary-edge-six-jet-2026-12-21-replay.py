import sympy as S,pickle
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1
 return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b
@lru_cache(None)
def ch(k,l,A,B):
 T=A+B+A*B;BB=1+B;CC=1+A
 al=F(3,2)+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 M,N=k+1,l+1
 a=b=F()
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h
   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)
   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5
 return a,b

e=S.symbols('e',positive=True);i=S.I
a=i;b=-(1+e)*(1+i)/2;y0=e/(1+e)
rows=pickle.load(open(sys.argv[1],'rb'))
assert len(rows)==15842
assert min(I+K+P+Q for I,J,K,L,M,N,P,Q,r,s in rows)==6
group={}
for (I,J,K,L,M,N,P,Q,r,s),c in rows.items():
 if I or K+P+Q!=6:continue
 h=S.cancel(c*(b*y0)**J*a**L*(b*(1-y0))**M*(b*y0)**P*((1-i)/(2*(1+e)))**Q,extension=i)
 group[r,s]=group.get((r,s),0)+h
assert set(group)=={(4,0),(4,1),(4,2)}
ans=[0,0]
for (r,s),h in group.items():
 for j,v in enumerate(ch(r,s,a,b)):ans[j]+=h*v
assert S.cancel(ans[0]-S.Rational(16,15015)*(-1+i)*e**11*(e+i),extension=i)==0
assert S.cancel(ans[1],extension=i)==0
print("PASS: universal exceptional edge degree six, nonzero rational Gaussian coefficient and zero Phi coefficient")

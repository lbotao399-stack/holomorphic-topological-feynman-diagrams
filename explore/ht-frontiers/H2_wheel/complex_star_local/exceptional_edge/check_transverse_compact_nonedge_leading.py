import pickle,sys
from fractions import Fraction as F
from math import factorial
from collections import defaultdict
from functools import lru_cache
from sympy.polys.domains import QQ
from sympy.polys.rings import ring
D=QQ.frac_field('a');a=D.gens[0]; b=-a/(1+a)
RR,s,x,y=ring('s x y',D); s1=1-s
L=a/(1+a)*x-a*y; K=a/(1+a)*x+y
U=s*(s+L); V=s1*(s1-L)
U2=s*K+a*b*x*y; V2=-s1*K+a*b*x*y
@lru_cache(None)
def g(n):
 if n==0:return F(1)
 return (n-F(1,2))*g(n-1) if n>0 else g(n+1)/(n+F(1,2))
@lru_cache(None)
def coeff(r,t,kind):
 m=r+t
 if kind=='s':
  return F(factorial(5-r)*factorial(5-t))*g(m-5)/g(7)
 return g(r+1)*g(t+1)*g(4-m)/g(7)
R=pickle.load(open(sys.argv[1],'rb'))
assert len(R)==15842
assert min(k[6]+k[7] for k in R)==2
assert min(k[6]+k[7]+k[8]+k[9] for k in R)==8
for kind,N in [('s',2),('s',3),('r',8)]:
 A=defaultdict(lambda:D.zero)
 for (i,j,k,l,m,n,p,q,r,t),c in R.items():
  d=r+t
  e=p+q+(0 if kind=='s' else d)
  if e>N or e<N-1:continue
  f=c*D(coeff(r,t,kind))*(1+a)**(r-t)*a**(i+l)*b**(j+m)
  w=i+j+k;z=l+m+n
  if e==N:
   A[(w,z,p,q,0)]+=f
  else:
   assert kind=='s'
   d0=F(9,2)-d
   beta=-r-d0+F((6-r)*(6-t))/(1+d0)
   for flag,h in enumerate((D(beta)-(j+m)/a,i,j,-l,-m,p,q)):
    if h:A[(w,z,p,q,flag)]+=f*h
   # flag 0,1,2,3,4,5,6 ; first-order variants all carry underlying stars with p+q=N-1.
   # distinguish first-order 0 from base 0 by p+q.
 out=RR.zero
 for (w,z,p,q,flag),f in A.items():
  if not f:continue
  if flag==0:out+=f*s**w*s1**z*U**p*V**q
  elif flag==1:out+=f*x*s**(w-1)*s1**z*U**p*V**q
  elif flag==2:out+=f*y*s**(w-1)*s1**z*U**p*V**q
  elif flag==3:out+=f*x*s**w*s1**(z-1)*U**p*V**q
  elif flag==4:out+=f*y*s**w*s1**(z-1)*U**p*V**q
  elif flag==5:out+=f*s**w*s1**z*U**(p-1)*V**q*U2
  else:out+=f*s**w*s1**z*U**p*V**(q-1)*V2
 assert not out, (kind,N,len(out))

import sympy as S
I=S.I
assert S.expand(-S.sqrt(2)*(1+I)/32*I*45056*S.sqrt(2)/257985)==2816*(1-I)/257985
print("PASS: universal singular normal orders 2 and 3, regular order 8, and oriented midpoint benchmark")

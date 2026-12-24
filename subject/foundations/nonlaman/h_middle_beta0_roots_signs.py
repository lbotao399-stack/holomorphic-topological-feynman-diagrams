from fractions import Fraction as F
from math import comb
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):c[i+j]+=u*v
 return c
N=96;P=[F(0)]*(N+1);w=[F(-1,3),F(2,3)];q=[F(1)];c=F(1)
for n in range(N+1):
 for i,v in enumerate(q):P[i]+=c*v
 q=mul(q,w);c*=F(-1,2)-n;c/=n+1
E=F(3,2)*F(1,3)**(N+1)
I=[sum(v*F(comb(2*(i+j),i+j),4**(i+j)) for i,v in enumerate(P)) for j in range(2)]
lo=(I[1]-E)/(I[0]+E);hi=(I[1]+E)/(I[0]-E)
assert 0<lo<hi<F(1,2)
print('I1/I0 rigorous rational bracket',float(lo),float(hi))
def ev(coeff,b):
 return sum(c*b**k for k,c in enumerate(coeff))
A=[75,8,-28,-8,1];B=[-15,-22,10,2,1]
def phi(b):
 return sorted(-ev(A,b)-3*t*ev(B,b) for t in [lo,hi])
first=(F('1.248854809541'),F('1.248854809542'))
second=(F('3.964559768880'),F('3.964559768881'))
assert phi(first[0])[1]<0 and phi(first[1])[0]>0
assert phi(second[0])[0]>0 and phi(second[1])[1]<0
print('strict whole quartic signs at 4 endpoints:',[tuple(map(float,phi(z))) for z in (*first,*second)])
J=[837,10560,13160,3872,-6338,-2896,280,272,29]
def bern_bounds(poly,l,r):
 d=len(poly)-1
 x=[sum(c*comb(k,j)*l**(k-j)*(r-l)**j for k,c in enumerate(poly) if k>=j) for j in range(d+1)]
 z=[sum(x[j]*F(comb(i,j),comb(d,j)) for j in range(i+1)) for i in range(d+1)]
 return min(z),max(z)
assert bern_bounds(J,*first)[0]>0 and bern_bounds(J,*second)[0]>0
assert bern_bounds(B,*first)[1]<0 and bern_bounds(B,*second)[0]>0
print('R1 strict root signs: positive at first crossing, negative at second')

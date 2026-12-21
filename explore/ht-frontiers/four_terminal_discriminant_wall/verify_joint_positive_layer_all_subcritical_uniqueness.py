import sympy as s
from math import comb
from itertools import product
l,Y,u,v=s.symbols('l Y u v')
R=s.Rational
T=(1+l)*(1-3*l)/2+(6*l-1)*Y+2*l/(1+l)*Y**2-4*l/(1+l)**2*Y**3
S=(5*l-1)/2+l*l/(1+l)*Y-2*l/(1+l)**2*Y**2
slabs=[(R(3,20),R(9,50),R(1,2)),(R(9,50),R(11,50),R(3,4)),(R(11,50),R(27,100),R(9,10)),(R(27,100),R(1,3),R(1))]
def bcoeff(poly,a,b,c):
 P=s.Poly(s.expand(s.cancel(poly).subs({l:a+(b-a)*u,Y:c*v})),u,v)
 d,e=map(int,P.degree_list())
 return {(i,k):sum(p*R(comb(i,j),comb(d,j))*R(comb(k,m),comb(e,m)) for (j,m),p in P.terms() if j<=i and m<=k) for i,k in product(range(d+1),range(e+1))}
for i,(a,b,c) in enumerate(slabs):
 cnd=-S if i<3 else -(s.diff(S,Y)+S/(2*Y))
 pol=((1+l)**2*T,(1+l)**2*(T+S),-s.diff(T,Y).subs(Y,c)*(1+l)**2,cnd.subs(Y,c)*(1+l)**2)
 S0=[bcoeff(p,a,b,c) for p in pol]
 for j,w in enumerate(S0):
  assert min(w.values())>=0
  zero=[q for q,value in w.items() if value==0]
  if i==3 and j==0:assert zero==[(max(q[0] for q in w),0)]
  else:assert not zero
 print('exact whole slab',a,b,c,*(float(min(w.values())) for w in S0),flush=True)
print('positive-root uniqueness for every 0<=lambda<=1/3 in the positive-phase layer',flush=True)

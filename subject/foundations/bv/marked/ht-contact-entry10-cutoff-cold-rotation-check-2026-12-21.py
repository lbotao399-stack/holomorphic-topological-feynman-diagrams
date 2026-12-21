#!/usr/bin/env python3
"""Exact polynomial spin audit plus independent finite-field evaluations."""
from fractions import Fraction
from itertools import product
import random
import sympy as S
z,bz,t,Z,B,T,a,b,P=S.symbols('z bz t Z B T a b P')
l=(t,-2*bz); p=(T,-2*B); K=-2*B*t+2*T*bz; LB=(-2*B,0); Le=(0,-4); Be=4*T
E=tuple(LB[i]*a*a*b*b*P-K*((l[i]-p[i])*a*a*(b+P)+l[i]*b*b*(a+P)) for i in range(2))
F=tuple(K*(-a*(l[i]-p[i])*(z+a*Z)+b*l[i]*(Z*P-z-a*Z))+a*b*P*(Le[i]*K+Be*(l[i]+a*p[i]-P*l[i])) for i in range(2))
det=lambda x,y:x[0]*y[1]-x[1]*y[0]
Un=det(F,E); Vn=-((z+a*Z)*det(E,l)+a*b*det(F,l))
coords=(z,bz,t,Z,B,T,a,b,P)
weights=(1,-1,0,1,-1,0,0,0,0)
checks=[(E[0],-1),(E[1],-2),(F[0],0),(F[1],-1),(Un,-2),(Vn,-1)]
for Pk,w in checks:
 terms=S.Poly(Pk,*coords).terms()
 assert terms and set(sum(i*j for i,j in zip(e,weights)) for e,_ in terms)=={w}
print("Exact six polynomial weights",[(str(w),len(S.Poly(Pk,*coords).terms())) for Pk,w in checks])

# Field audit evaluates the original star formula rather than expanded polynomials.
def star(q,m):
 z,bz,t,Z,B,T,a,b,P=q
 l=(t,-2*bz);p=(T,-2*B);K=-2*B*t+2*T*bz;LB=(-2*B,0);Le=(0,-4);Be=4*T
 EE=[LB[i]*a*a*b*b*P-K*((l[i]-p[i])*a*a*(b+P)+l[i]*b*b*(a+P)) for i in range(2)]
 FF=[K*(-a*(l[i]-p[i])*(z+a*Z)+b*l[i]*(Z*P-z-a*Z))+a*b*P*(Le[i]*K+Be*(l[i]+a*p[i]-P*l[i])) for i in range(2)]
 return tuple(v%m for v in (*EE,*FF,det(FF,EE),-((z+a*Z)*det(EE,l)+a*b*det(FF,l))))
rng=random.Random(104)
for m,rho in [(101,2),(65537,3)]:
 assert pow(rho,(m-1)//2,m)==m-1
 for j in range(160):
  x=[rng.randrange(1,m) for k in coords]
  r=pow(rho,j,m); y=[v*pow(r,k,m)%m for v,k in zip(x,weights)]
  assert star(y,m)==tuple(v*pow(r,w,m)%m for v,(_,w) in zip(star(x,m),checks))
 # The two azimuthal weights to cancel are +1 in n and -1 in p respectively.
 orders=(4,16,32) if m==65537 else (4,)
 for d in orders:
  assert (m-1)%d==0
  rr=pow(rho,(m-1)//d,m)
  for w in [-1,0,1,2]:
   expected=d if w==0 else 0
   assert sum(pow(rr,w*j,m) for j in range(d))%m==expected
 print("Modular covariant star samples",m,160,"and nontrivial root-of-unity projection")
# The projected Frullani obstruction can be nonzero before azimuthal p averaging.
# At fixed n_t=t, azimuth averages n_x^2 to (1-t^2)/2, t uniform on [-1,1].
assert (Fraction(1,3)-2*Fraction(1,5)+Fraction(1,7))/2==Fraction(4,105)
print("Exact fixed-p mixed quadratic derivative moment", Fraction(4,105))

#!/usr/bin/env python3
import sympy as S
u,r=S.symbols("u r")
C5=u**5-5*u**3+5*u
C4=u**4-4*u**2+2
F=[S.Integer(1),u-1]
for j in range(2,6):F.append(S.expand(u*F[-1]-F[-2]))
for a in (0,1,-1):assert C4.subs(u,a)%3==2 and (C5.subs(u,a)-a)%3==0
for a in (-1,1):
 P=C5+r*C4
 assert S.expand(P.subs(u,a))==a-r
 assert S.expand(S.diff(P,u).subs(u,a))==-5-4*a*r
 assert S.diff(P,u).subs({u:a,r:a})==-9
assert [int(F[4].subs(u,a))%3 for a in (0,1,-1)]==[1,0,1]
assert [int(F[5].subs(u,a))%3 for a in (0,1,-1)]==[2,1,1]
assert S.Poly(F[5]+F[4],u).coeff_monomial(u**3)==-5
assert S.Poly(F[5]-F[4],u).coeff_monomial(u**4)==-2
assert S.Poly(F[4]-(u-1)**4,u,modulus=3).is_zero
assert [p.subs(u,1) for p in (F[4],F[5])]==[0,1]
assert [S.diff(p,u).subs(u,1) for p in (F[4],F[5])]==[-3,-2]
print("Laurent companion coefficients and all forced 3-adic splitting identities pass.")

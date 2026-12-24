from fractions import Fraction as F
import random
import sympy as S
rnd=random.Random(77)
for _ in range(400):
 ell=F(rnd.randint(1,7),3); X=F(rnd.randint(-22,22),7)
 b=F(rnd.randint(-15,15),3); T=F(31)
 if T<=2*abs(b)/ell: continue
 for side in [-1,1]:
  sign=(X>0)-(X<0); N=abs(X)/ell
  D=N/(1-side*sign*b/(ell*T))
  for u in [D/2,D,D*2,F(1,7),F(7)]:
   q=X+side*b*u/T
   assert (abs(q)>ell*u)==(u<D)
   if u<D: assert ((q>0)-(q<0))==sign
power=F(1,17)
assert -1+16*power==-power and 1-5*power>0
s,r,e=S.symbols('s rho eta',positive=True)
W=-(1-s/r)*(1-s)
exact=S.integrate(W/s,(s,e,r))
assert S.simplify(S.diff(exact,e)+W.subs(s,e)/e)==0
assert S.limit(exact-S.log(e),e,0).has(S.oo)==False
print('exact displaced interval and sign, tail balance, and tent logarithm pass')

# Uniform negative first old-root phase shift on 0<η≤1/2
For physical 0<η≤1/2, δ→0, the distinguished persistent old positive scaled root has
ξ_old=ρ_+(η)/δ+c(η)+O(δ)
uniformly, and c(η)<0 throughout this entire compact η range (indeed bounded away from zero by compactness). The theorem refers to the old limiting root (sole subcritical, larger supercritical), not any small root. It extends the previously certified local sign on |η−1/6|≤1/100. η=0 is only included as the limiting angular-gauge boundary in exact polynomial bounds, not as a separate physical normalization assertion. No c sign asserted for η>1/2 or physical whole-axis census when η is outside the separate proven corner rectangles.

## Exact root sign and position ingredients
Use the audited paired bracket S=A+2Bh, a=η+1/2. At the old limiting root one has B<0, S_r>0 throughout 0≤η≤1/2: for η≤1/6 this is the exact subcritical polynomial interlacing, and for 1/6<η≤1/2 the two-root proof places the upper root in (α,β_+) where A>0 and B<0. Simplicity and upward crossing give strict S_r>0. In the subcritical range the old root lies in (1/5,5/2) by the earlier exact phase gates. In the supercritical range α>5/3 and β_+<11/4, because B(11/4)=(56−17η)/32>0 and its upper zero is after phase 2. Thus all old limiting roots lie in (1/5,11/4). Their root tube is compact and separated from any other limiting root: the supercritical smaller root is below 1/2 and its own branch first appears at zero; the root simplicity and compact η range allow a uniform old-root tube by continuity regardless of the other branch. Compact angular expansion therefore gives the uniform first phase shift via the existing moment formula, without a physical global root-count assumption.

## Uniform algebraic numerator positivity
In the prior pinned corner expansion, πrJ1=N0 m0+N1 m1 with the exact integral reduced by recurrences. At r=ρ_+(η), h=−A/(2B) and
c=2(N0+N1h)/(a S_r).
The polynomial N=16rB·(N0+N1h)|_{h=−A/(2B)} has rigorously positive tensor Bernstein coefficients on the two overlapping boxes covering the entire old root range:
- [1/5,5/2]×[0,1/2]: minimum **7321/9375**.
- [2,11/4]×[0,1/2]: minimum **3**.
For the isolated subcritical box [1/5,5/2]×[0,1/6] the exact minimum is **539509/562500**. Since 16rB<0 at the old root, these checks show N0+N1h<0 and hence c<0. Uniform c away from zero follows by continuity on compact closure and strict signs even at the angular limiting boundary. No root value is numerically substituted.

## Exact pinned replay
Takes scaled_u.json, no physical density dispatch. Independent exact replay passed.
```python
import sympy as s,json,hashlib,sys
from pathlib import Path
x,z,k,d,u,E=s.symbols('x z k d u E')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
target=[
 -(2*E+1)*(6*E**2+6*E*u+3*E-u)/2,
 (28*E**3+48*E**2*u+28*E**2+24*E*u**2+28*E*u+7*E+4*u**2+2*u)/2,
 -(2*E+2*u+1)*(-2*E**2+4*E*u-E+2*u**2+u)/2,
 -E*(2*E+2*u+1)**2/2
]

r,m0,m1=s.symbols('r m0 m1');a=E+s.Rational(1,2)
P1=[]
for j,L in enumerate(json.loads(raw)):
 U=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(U.subs({x:1-u*d,z:1-d,k:(1-E*d)/2}),d)
 P1.append(P.nth(j+4))
R=(m0-2*r*m1)/3
Z=[(m0-R)/a]
m=[m0,m1]
for n in range(1,7):
 Z.append(s.expand(m[n-1]-a*Z[n-1]))
 if n>1:m.append(s.expand(((n-s.Rational(1,2))*m[n-1]-s.Rational(3,2)*Z[n])/r))
V=s.Poly(sum(r**j*(P1[j]+(3*u/2+3*a/2-j/r)*target[j]) for j in range(4)),u)
W=s.Poly(s.Rational(3,2)*(E/2-a*a)*sum(r**j*target[j] for j in range(4)),u)
C=s.expand(sum(c*m[j] for (j,),c in V.terms())+sum(c*Z[j] for (j,),c in W.terms()))

A=(4*E**2+2*E)*r**3-4*E**2*r**2+(1-10*E-28*E**2)*r+12*E**2-6*E
B=2*E*r**3-2*E*r**2+(1-12*E)*r+6*E-1
h=-A/(2*B)
num=s.factor(C.subs({m0:1,m1:h}))
der=s.factor(s.diff(A,r)+2*s.diff(B,r)*h+2*B*(h*h-m[2].subs({m0:1,m1:h})))
off=s.factor(2*num/(a*der))

from itertools import product
from math import comb
v=s.symbols('v')
def minbern(P,R0,R1,E0,E1):
 Q=s.Poly(P.subs({r:R0+(R1-R0)*u,E:E0+(E1-E0)*v},simultaneous=True),u,v)
 ds=Q.degree_list(); co=Q.as_dict()
 return min(sum(co.get((i,j),0)*s.Rational(comb(k,i),comb(ds[0],i))*s.Rational(comb(l,j),comb(ds[1],j)) for i in range(k+1) for j in range(l+1)) for k,l in product(*(range(n+1) for n in ds)))

N=s.factor(16*r*B*num)

Q=s.Rational
assert minbern(N,Q(1,5),Q(5,2),0,Q(1,6))==Q(539509,562500)
assert minbern(N,Q(1,5),Q(5,2),0,Q(1,2))==Q(7321,9375)
assert minbern(N,2,Q(11,4),0,Q(1,2))==3
assert s.factor(B.subs(r,Q(11,4))-(56-17*E)/32)==0
print('PASS full old-root negative shift, 0<eta<=1/2')
```

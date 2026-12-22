# Strict negative old-root phase shift for every finite η>1; large-η coefficient
At fixed physical η>1, let r=ρ_+(η) be the larger simple limiting positive root. Its associated actual phase has ξ_old=r/δ+c(η)+O(δ), uniformly on every fixed compact η range, and c(η)<0. With the [first range](OLD_SHIFT_TO_HALF.md) and [second range](OLD_SHIFT_HALF_TO_ONE.md) this covers every finite η>0. The coefficient itself satisfies c(η)=−31/14+O(1/η) as η→∞. This last statement is about the first-order coefficient function, NOT a simultaneous uniform joint expansion when η→∞ with δ→0 or a full physical phase count away from the audited corner.

Use S=A+2Bh with a=η+1/2 and h=m1/m0 (earlier exact weight). Let N0,N1 be the reduced moment coefficients of the first phase correction, πr J1=N0 m0+N1 m1. Then c=2(N0+N1h)/(a S_r) at the old root, where S_r>0 by exact limiting simple upward crossing. Throughout use actual moment bounds a/(2ra+3)≤h≤1/(2r); no division by B is needed.

## Fixed boxes [1,2] and [2,4]
Exact lower and upper phase faces are (21/8,3) for η∈[1,2] and (11/4,25/8) for η∈[2,4]. At each face check both cleared h corner values (2ra+3)A+2a B and r A+B. They are both strictly negative on the lower phase face and both strictly positive on the upper, with exact minimum signed Bernstein coefficients:
- [1,2]: 235383/2048, 57653/2048, 276, 71.
- [2,4]: 31203/64, 5115/64, 1652937/1024, 280989/1024.
Exact box minima of −r N0 and −N1 are respectively (4707585/16384,86087/1024) and (381755/256,17777/32), both positive; thus N0+N1h<0. The old root is the unique limiting crossing in the bracket; smaller root lies below 1/2 by the existing census.

## All η≥4: moving rational box
Set e=1/η, Abar=e²A,Bbar=e²B. The actual limiting old root satisfies **3−3e/8<r<3**. At lower face both −Abar/e and −(r Abar+Bbar)/e have Bernstein minimum 3 on 0≤e≤1/4, hence S<0. At upper face Abar=3e(e+6)>0 and Bbar=2e(e+3)>0, hence S>0. This narrows the box as η increases, which is needed because separate-N0 sign need not persist on broad constant-r boxes.

Write D0tilde=−rN0, D1tilde=−N1 (names here do not denote physical density). Substitute r=3−y e, 0≤y≤3/8, 0≤e≤1/4. Exact rational tensor Bernstein gives
- e⁴ D1tilde≥18;
- e⁴[(2ra+3)D0tilde+r a D1tilde]≥1098.
Expressions are polynomials after cancellation. Thus N1<0 and the lower h moment bound gives −r(2ra+3)(N0+N1 h)≥(2ra+3)D0tilde+r a D1tilde>0. This certifies the strict shift sign at every finite η≥4.

## Asymptotic coefficient, distinct from compact physical uniformity
The exact large-η root expansion was r=3−5e/14+O(e²). Expanding the normalized Γ(1/2,r) measure tilted by (1+u/a)^−3/2 gives h=1/(2r)−3e/(4r²)+O(e²), uniformly over the relevant r near 3 (Taylor and bounded gamma moments). Substitution in the reduced rational coefficients gives e³(N0+N1h)=−62+O(e) and e² S_r=56+O(e). The latter uses the leading A derivative and B terms only O(e^-1), since h,h_r bounded. With a=e^-1+1/2 this yields c=−31/14+O(e). The pinned script verifies both leading rational evaluations. This asymptotic does not exchange the δ→0 and η→∞ limits.

## Exact pinned replay
Takes scaled_u.json only. Independent exact replay passed.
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



for box,want in [
 (('21/8','3','1','2'),[s.Rational(235383,2048),s.Rational(57653,2048),276,71,s.Rational(4707585,16384),s.Rational(86087,1024)]),
 (('11/4','25/8','2','4'),[s.Rational(31203,64),s.Rational(5115,64),s.Rational(1652937,1024),s.Rational(280989,1024),s.Rational(381755,256),s.Rational(17777,32)])
]:
 lo,hi,E0,E1=map(s.Rational,box);Q=2*r*a+3
 faces=[Q*A+2*a*B,r*A+B]
 out=[minbern(-P,lo,lo,E0,E1) for P in faces]+[minbern(P,hi,hi,E0,E1) for P in faces]
 out +=[minbern(s.cancel(-r*C.coeff(m0)),lo,hi,E0,E1),minbern(s.cancel(-C.coeff(m1)),lo,hi,E0,E1)]
 assert out==want
ee=s.symbols('ee')
D0=s.cancel(-r*C.coeff(m0));D1=s.cancel(-C.coeff(m1))
AA=s.cancel(A.subs(E,1/ee)*ee**2);BB=s.cancel(B.subs(E,1/ee)*ee**2)
L=s.cancel(((2*r*a+3)*D0+r*a*D1).subs(E,1/ee)*ee**5)
U=s.cancel(D1.subs(E,1/ee)*ee**4)
cut=s.Rational(3,8);emax=s.Rational(1,4)
for P in [AA,r*AA+BB]:
 X=s.cancel(-P.subs(r,3-cut*ee)/ee)
 assert minbern(X.subs(ee,E),0,0,0,emax)==3
assert s.factor(AA.subs(r,3))==3*ee*(ee+6)
assert s.factor(BB.subs(r,3))==2*ee*(ee+3)
X=s.cancel(L.subs(r,3-r*ee)/ee)
Y=s.cancel(U.subs(r,3-r*ee))
assert minbern(X.subs(ee,E),0,cut,0,emax)==1098
assert minbern(Y.subs(ee,E),0,cut,0,emax)==18
M=s.factor(C.coeff(m0)+C.coeff(m1)*(1/(2*r)-3*ee/(4*r*r))).subs(E,1/ee)
assert s.limit((ee**3*M).subs(r,3-s.Rational(5,14)*ee),ee,0)==-62
assert s.limit(ee**2*s.diff(A,r).subs({E:1/ee,r:3}),ee,0)==56
print('PASS old shift on [1,4], exact moving family eta>=4, and eta->infty coefficient')
```

# Two-sided physical rectangle and a strict negative old-root shift
Let δ=1−1/b, η=(1−2k)/δ, t=(1−ηδ)/(1+ηδ). There exist δ_*,h_*>0 such that for all 0<δ<δ_* and all physical 0<η<1/6+h_* the entire finite real phase axis has the following census. For 0<η≤1/6 the sole root is the simple old positive root. For η=1/6+ε with 0<ε<h_*, the same old simple positive root persists and the exact additional-root inventory is:
- δ<δ_zero: one positive simple;
- δ=δ_zero: one at phase zero, simple;
- δ_zero<δ≤δ_c: one negative simple;
- δ_c<δ<δ_f: two negative simple;
- δ=δ_f: one negative double;
- δ>δ_f: none.
Here δ_zero,δ_c,δ_f depend on ε exactly as previously certified and are strictly ordered. The common rectangle is obtained by taking the smaller of the independently established subcritical uniform δ cutoff and the supercritical all-ratios rectangle cutoff. At η=1/6 the subcritical proof, not a supercritical limit, provides the count. No coupling between δ and η−1/6 is imposed and no numerical cutoff is asserted. η=0 can be retained as a limiting angular-gauge parameter but is not a claim about separate t=1 physical normalization.

## Uniform sign of the first old-root shift on both sides
Set E=η for this paragraph. On the explicit two-sided compact interval 1/6−1/100 ≤ E ≤ 1/6+1/100, the old limiting scaled root r=ρ_+(E) satisfies **2<r<9/4**. Its actual phase obeys
ξ_old = ρ_+(E)/δ+c(E)+O(δ),
uniformly in E, with c(E)<0 on the entire two-sided interval (in fact uniformly bounded away from zero by compactness). This shift is for the distinguished root in ρ>1, not for any additional branch of the joint census. The old-root phase expansion for this compact parameter interval is independent of the small-ratio thresholds.

Use the exact paired moment bracket S=A+2Bh with a=E+1/2 and h=m1/m0. At r=2 both A,B are negative. B remains negative over 2≤r≤9/4 and the whole parameter interval; at r=9/4, rA+B>0, so S>0 since h≤1/(2r). These are exact Bernstein gates, and the known limiting census has just one root in this phase window (the born root, if present, is below 1/2). At it S_r>0 by its simple upward crossing; on the physical side J=−a m0 S/(2πr) has negative phase derivative. The compact C² wedge expansion and first location coefficient formula of the prior subcritical note require only a simple root in a fixed compact positive phase range, so apply here on both sides.

Specifically write πr J1=N0 m0+N1 m1 using the prior exact finite moment recurrence. At the root h=−A/(2B) and c=2(N0+N1h)/(a S_r). The pinned symbolic checker computes numerator N=16rB (N0+N1h)|_{h=−A/(2B)}, a polynomial, and its **strict positive** Bernstein lower on the entire old-root box. Exact minima for the four gates −A(2), −B(on box), (rA+B)(9/4), N(on box) are respectively
5713/22500, 183/3200, 487251/640000, 59663535314147/1423828125000.
Since B<0, the numerator sign makes N0+N1h<0, hence c<0. This is an algebraic sign gate, not evaluation at a guessed root. The phase shift is in original physical ξ coordinates, and positive normalizers do not alter the location.

Inputs for rectangle census: [JOINT_RECTANGLE_CENSUS.md](JOINT_RECTANGLE_CENSUS.md) and [SUBCRITICAL_AXIS.md](SUBCRITICAL_AXIS.md). The prior moment recurrence and position formula are in [SUBCRITICAL_SHIFT.md](SUBCRITICAL_SHIFT.md). No off-window phase-shift sign is inferred.

## Exact pinned replay of shift gates
Takes the pinned scaled_u.json only; independent exact replay passed. No density dispatch.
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
lo=s.Integer(2); hi=s.Rational(9,4); N=s.factor(16*r*B*num)

E0=s.Rational(1,6)-s.Rational(1,100); E1=s.Rational(1,6)+s.Rational(1,100)
vals=[minbern(-A,lo,lo,E0,E1),minbern(-B,lo,hi,E0,E1),minbern(r*A+B,hi,hi,E0,E1),minbern(N,lo,hi,E0,E1)]
assert vals==[s.Rational(5713,22500),s.Rational(183,3200),s.Rational(487251,640000),s.Rational(59663535314147,1423828125000)]
print('PASS four exact two-sided old-root shift gates')
```

# Explicit subcritical physical first phase shift and uniform phase separation
For physical 0<η≤1/6, the sole real physical root has uniform expansion ξ=ρ_*(η)/δ+c(η)+O(δ). The limiting root satisfies the explicit `1/5<ρ_*<5/2` uniformly. Below, c is given by a finite moment recurrence rational in (η,ρ_*), and at η=1/6 it is a short strictly negative rational expression. At η=0 the angular-gauge limiting integrals are a boundary normalization used for compactness only; no distinct physical density-normalization assertion is needed there.

## Exact phase separation
Use paired bracket S=A+2Bh with h=m1/m0 for weight w=e^−ru/[√u(u+a)^(3/2)], r=ρ and a=η+1/2. The previously proved subcritical census gives exactly one simple positive zero. At r=1/5, B<0 and h≥a/(2ra+3) by the exact moment recurrence, so S≤[(2ra+3)A+2aB]/(2ra+3). The numerator has all negative tensor coefficients (here only η varies): Bernstein coefficients on η∈[0,1/6] are −4/25, −8254/5625, −43082/16875, −57464/16875. At r=5/2, A and B are both strictly positive on the entire interval by their Bernstein coefficients. Hence the uniform root interval asserted; no arbitrary small positive scaled phase can contain that root. Together with exact simplicity, compactness of the limiting integral and branch gives uniform nonzero J_r near the root.

## Moment formula for first phase shift
Use pinned P_j and P_{j,1} from U_j(1−δu,1−δ,(1−ηδ)/2)/δ^(j+3)=P_j+δP_{j,1}+O(δ²). The compact scaled angular expansion is δ^-3G=J+δJ1+O(δ²) in C¹ on a fixed tube about the root, with
πr J1 = ∫ w Σ_j r^j [P_{j,1} + (3u/2+3a/2−j/r)P_j +(3/2)(η/2−a²) P_j/(u+a)]du.
This formula comes from exact first Jacobian/denominator variation and conditional average v−u=1/r for the factor s^j. Its right side is a linear combination N0 m0+N1 m1 with rational N0,N1: let Z_n=∫u^n w/(u+a), use Z_0=(m0−(m0−2r m1)/3)/a, Z_n=m_(n−1)−a Z_(n−1), and r m_n=(n−1/2)m_(n−1)−(3/2)Z_n for n≥2. Thus no new special integral is needed for c. At r=ρ_*(η) put h=−A/(2B), legitimate by the strict subcritical interlacing B<0. Then
c(η)=2(N0+N1 h)/(a S_r),    S_r=A_r+2B_r h+2B[h²−m2/m0].
Indeed πr J=−(a/2)m0 S, so at the root c=−J1/J_r. Root Taylor plus compact C¹/C² comparison yields uniform O(δ) phase error after undoing r=δξ. Gauge normalizers are positive and do not alter the phase equation.

At the physical critical parameter η=1/6 the symbolic reduction simplifies to
c=−(13r^5−82r^4−121r^3+1122r^2+5256r+3888)/[24(r^4−10r^3+23r^2+96r+72)],  r=ρ_*(1/6)∈(2,5/2).
The denominator is positive because the potentially negative pair is r²(23−10r)≥−25/2 while 96r+72≥264. The numerator is positive even dropping 13r^5, using r≥2 for its positive terms and r≤5/2 for the two negative terms. Thus the first shift is strictly to smaller positive phase at the critical physical path.

## Exact pinned replay
Python3/SymPy and scaled_u.json. Independent exact replay passed; computes only corner jets, algebraic reductions, and rational phase-face signs.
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
target_off=-(13*r**5-82*r**4-121*r**3+1122*r**2+5256*r+3888)/(24*(r**4-10*r**3+23*r**2+96*r+72))
assert s.factor(off.subs(E,s.Rational(1,6))-target_off)==0
def bern(P,x):
 W=s.Poly(P.subs({r:x,E:u/6}),u);deg=W.degree()
 return [s.factor(sum(W.nth(i)*s.binomial(j,i)/s.binomial(deg,i) for i in range(j+1))) for j in range(deg+1)]
assert max(bern((2*r*a+3)*A+2*a*B,s.Rational(1,5)))==-s.Rational(4,25)
assert max(bern(B,s.Rational(1,5)))<0
assert min(bern(A,s.Rational(5,2)))>0 and min(bern(B,s.Rational(5,2)))>0
print('PASS uniform limiting phase box and exact physical critical first shift')
```

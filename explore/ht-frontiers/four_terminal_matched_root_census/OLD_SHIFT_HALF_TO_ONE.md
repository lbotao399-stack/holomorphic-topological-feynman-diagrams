# Strict negative old-root phase shift for η∈[1/2,1], independent of sign(B)
For η∈[1/2,1], the persistent larger limiting root lies in (5/2,23/8), and its corresponding actual small-δ physical phase satisfies ξ_old=ρ_+(η)/δ+c(η)+O(δ) uniformly with c(η)<0. This does not require B to be nonzero or to retain one sign at the root; it applies even through any B=0 crossing. No whole-axis physical count outside the prior rectangles or c sign past η=1 is inferred.

Let r=ρ, a=η+1/2, S=A+2B h, and h=m1/m0 for the exact earlier normalized moment. The limiting census gives exactly two simple roots for this η interval and the smaller lies below 1/2. Bounds h_lower=a/(2ra+3), h_upper=1/(2r) at both phase faces give strict sign of the actual paired S, whichever sign B has: after positive clearing the corner values are (2ra+3)A+2aB and rA+B. At r=5/2 both are negative, at r=23/8 both positive. Exact signed Bernstein minima are 89/4, 59/8, 74821/1024, 51361/2048. Thus the box encloses the old root, which has S_r>0 by simple upward crossing.

Write πr J1=N0 m0+N1 m1 for the exact first corner correction via the previously audited moment recurrence. This time no substitution h=−A/(2B) is used. Direct tensor Bernstein on the entire r×η box gives −r N0≥8221/128 and −N1≥1337/64. Since r>0 and h>0, N0+N1 h<0 strictly and uniformly regardless of B. The root shift c=−J1/J_r=2(N0+N1h)/(a S_r) is therefore strictly negative. Compact simplicity and the uniform C² angular wedge expansion justify the physical phase error O(δ). Only pinned algebra and rational coefficient signs are computed, not root approximations.

## Exact pinned replay
Takes scaled_u.json. Independent exact replay passed.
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

lo=s.Rational(5,2); hi=s.Rational(23,8); E0=s.Rational(1,2); E1=s.Integer(1)
Q=2*r*a+3
faces=[Q*A+2*a*B,r*A+B]
out=[minbern(-P,lo,lo,E0,E1) for P in faces]+[minbern(P,hi,hi,E0,E1) for P in faces]
K=[minbern(s.cancel(-r*C.coeff(m0)),lo,hi,E0,E1),minbern(s.cancel(-C.coeff(m1)),lo,hi,E0,E1)]
assert out==[s.Rational(89,4),s.Rational(59,8),s.Rational(74821,1024),s.Rational(51361,2048)]
assert K==[s.Rational(8221,128),s.Rational(1337,64)]
print('PASS B-independent old shift on eta in [1/2,1]')
```

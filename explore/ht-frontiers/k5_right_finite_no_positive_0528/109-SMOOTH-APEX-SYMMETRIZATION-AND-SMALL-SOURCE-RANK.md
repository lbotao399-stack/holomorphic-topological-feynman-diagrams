> **Normalization correction in progress (2026-12-22).** The 3:4:5 small-source exact matrix, determinant, and separate leading signatures quoted in the first section below use mass-normalized printed coefficients for two channels. The physical shape channels require an extra apex-dependent factor and must be recomputed. Do not use these numerical constants or the first section's resulting rank assertion pending the replacement calculation. The separate smooth-regulator identity in the second section and the independently checked true right-onset shell and wide-five results do not rely on this calculation.

# Smooth symmetrization of signed K5 apex caps

Two different statements, one directly data-only and one a geometry-prescribed regulator. Neither asserts that a raw equal-weight phase-coherent sum is full-rank at the actual right onset.

## Data-only equal average of phase-free per-apex profiles: exact small scalene rank

Measure the cutoff around each of the three vertices. Compute three normalized affine-extracted shape channels separately by a shared five-cap Chebyshev basis (1,U0,g,gz²,gz⁴). Each removes its own arbitrary common nonzero gain/phase and common offset by dividing by the extracted universal coefficient after dropping the offset. Average the resulting three vectors. The map is symmetric under permuting the physical vertices, and smooth across equal-side walls in any noncoincident noncollinear compact shape chart at small positive scale, because no apex selection occurs. If fully normalized full curves are available one can equivalently average them before extracting for the same leading coefficient calculation; the exact operational alternatives need not equal away from leading order. This protocol uses five cap LEVELS and three vertex scans, i.e. up to 15 raw samples, not five raw samples.

Use actual hyperbolic side lengths ε(l,m,n), valid for positive ε with fixed triangle inequalities, and fix l=3 as scale; choose m,n near 4,5. With sides (a,b) incident to a vertex and c opposite in Euclidean template units, the Euclidean leading local disk chart has R=(a+b)/2, u=(c²−(a−b)²)/(4ab), q=(a−b)²/(a+b)². For curvature −1 the disk entries are tanh(εa/2), tanh(εb/2), hence r_i=(ε/2)R+O(ε³); hyperbolic cosine law gives the same normalized angles through O(ε²), including template C¹. Thus one may use h=ε/2 as the small radius parameter. With leading r²B, r²A, r⁴C channels, the equal averages are h² times average R²B, h² times average R²A, and h⁴ times average R⁴C respectively. Applying the exact rational coefficient formulas to the three charts at (l,m,n)=(3,4,5) gives the rescaled matrix in (log h,m,n):
    [ −5017271/388800, −212674/151875, 954541/3888000 ]
    [ −1074899/12960, −177751/20250, −1369627/648000 ]
    [ −32720695/396, −1362277/198, −4663715/792 ]
with determinant −7503389174998157/96228000000. The fixed B root signatures R²B of the three apexes are distinct at leading order: −366667/103680, −319753/40500, and −253603/32000. Neither root signatures nor a selected vertex are needed by the equal-averaging protocol. The determinant proves actual local full rank for every sufficiently small positive h and for an open scalene side-ratio patch, by the previously proved C¹ profile remainder and continuity. It is not extrapolated to right onset or the apex-junction wall in shape space. The exact leading mass identity R²S0=a²+b²+c² is independent of the apex; thus normalized mass weighting with identical leading prephase source factor would give the same limiting determinant, but no unknown original phase coherence is assumed.

## Geometry-prescribed smooth regulator equals the chosen-apex cutoff exactly near actual right onset

Let x_i be squared pseudohyperbolic distance of the edge opposite index i. For δ>0 choose a smooth increasing comparator χ that is zero at t≤−1, one at t≥1, and satisfies χ(0)=1/2. One exact construction is χ(t)=f(1+t)/(f(1+t)+f(1−t)) for f(s)=exp(−1/s) if s>0 and 0 otherwise. Set w_i=∏_{j≠i}χ((x_i−x_j)/δ). The denominator of normalized weights is ≥1/4 (take a maximal x_i) and all functions are smooth in source shape. The permutation-invariant weighted sum of all three cap prescriptions is smooth in the wall neighborhood wherever the individual profiles are smooth. One implementation compatible with phase-free data uses normalized profiles or normalized channels. If a prescribed physical cap is specified as a weighted cutoff function before integration, linearity gives the corresponding linear raw weighted cap in any common physical normalization, without forcing independent phase calibration in the transition band.

If the maximum opposite edge x_i exceeds the next edge by δ, exactly w_i=1 and the other weights are identically zero, so the whole regulator is literally the already-studied single chosen-apex prescription on that open region. At the true right onset r≈.53157283005, the two shorter squared pseudodistances are r² and the opposite edge has 2r²/(1+r⁴), so the gap is r²(1−r⁴)/(1+r⁴)>1/5 already on 53/100≤r≤54/100 (use r²≥.53² and r⁴≤.54⁴). Thus δ=1/10 gives exact preservation on an open actual right-onset neighborhood of the signed reconstruction already certified there. This is a geometry-dependent choice of regulator and not an inference of the side weights from a single unknown-shape averaged data set. Unlike a hard rule, it has no kink across an equal-side wall, provided each separately prescribed cap is smooth there, as in the distinct-source neighborhood used above.

Standalone exact runner (Python 3 + SymPy, EXIT0), extending the previously replayable Laurent formula:
```python
from fractions import Fraction as F
from math import comb,factorial
import sympy as S
# delta degree, theta Laurent frequency, gamma Laurent frequency, relative split degree
class P:
 def __init__(s,x=0):
  s.a=x.a.copy() if isinstance(x,P) else (x if isinstance(x,dict) else {(0,0,0,0):F(x)})
 def __add__(s,t):
  t=P(t);z=s.a.copy()
  for k,v in t.a.items():z[k]=z.get(k,F(0))+v
  return P({k:v for k,v in z.items() if v})
 __radd__=__add__
 def __neg__(s):return P({k:-v for k,v in s.a.items()})
 def __sub__(s,t):return s+-P(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  t=P(t);z={}
  for (n,k,l,j),a in s.a.items():
   for (p,b,c,h),v in t.a.items():
    if n+p<=6 and j+h<=6:
     x=(n+p,k+b,l+c,j+h);z[x]=z.get(x,F(0))+a*v
  return P({k:v for k,v in z.items() if v})
 __rmul__=__mul__
 def __pow__(s,n):
  p=P(1)
  for j in range(n):p=p*s
  return p
 def __truediv__(s,t):return s*F(1,t)
def leg(n,direction,sg):
 return P({(n,direction*n,sg*direction*n,j):F(comb(n,j)*sg**j*2**n) for j in range(n+1)})
# tip with 1+j has phi theta-gamma (sg_geometry=-1), so its radius exponent sign is opposite gamma sign.
def term(n,direction,sg):
 X=leg(n,direction,sg)
 return P({(p,k,l,j):v*(-1)**j for (p,k,l,j),v in X.a.items()})
def ell(sg):
 return sum((term(n,1,sg)-term(n,-1,sg))/ (2*n) for n in range(1,7))
def fac(direction,sg,ex):
 a=F(1);Z=P(1)
 for n in range(1,7):
  a*=F(n-1-ex,n)
  Z=Z+a*term(n,direction,sg)
 return Z
ls=[P(0),ell(-1),ell(1)]
A=P(0)
for i in range(3):
 j,l=(i+1)%3,(i+2)%3
 X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
 score=sum(sum(X**(2*k)*Y**(2*(n-k))*F(1,factorial(2*k)*factorial(2*(n-k))) for k in range(n+1))-(Y*F(3,2))**(2*n)*F(1,factorial(2*n)) for n in range(1,4))
 for k,sg in ((1,-1),(2,1)):
  ex=F(-1) if i==k else F(-5,4)
  score=score*fac(1,sg,ex)*fac(-1,sg,ex)
 A=A+score

u,q=S.symbols('u q')
def general(n):
 out=0
 for (p,k,l,j),v in A.a.items():
  if p!=n or k:continue
  assert l%2==0 and j%2==0
  out+=S.Rational(v)*S.chebyshevt(abs(l)//2,1-2*u)*q**(j//2)
 return S.factor(out)
T2,T4,T6=map(general,(2,4,6))
print("L2",T2)
print("L4",T4)
print("L6",T6)
B=(51240*q*q*u*u-63560*q*q*u+12915*q*q-102480*q*u*u+102480*q*u-34230*q+51240*u*u-38920*u+595)/(5184*(1+2*u+q*(3-2*u))**2)
A2=(27720*q*q*u*u-32200*q*q*u+2835*q*q-55440*q*u*u+55440*q*u-17430*q+27720*u*u-23240*u-1645)/(864*(1+2*u+q*(3-2*u))**2)
S0=2+4*u+q*(6-4*u)
C=S.factor(-S.Rational(35,66)*T6/S0)

l,m,n=S.symbols("l m n", positive=True)
ref={l:3,m:4,n:5}
coef=(B,A2,C)
J=S.zeros(3,3)
W=[]
for a,b,c in ((l,m,n),(l,n,m),(m,n,l)):
 h=(a+b)/2; Q=(a-b)**2/(a+b)**2; U=(c**2-(a-b)**2)/(4*a*b)
 sab={u:U.subs(ref),q:Q.subs(ref)}
 assert S.cancel((h**2*S0.subs({u:U,q:Q})-(l**2+m**2+n**2)))==0
 for i,(f,power) in enumerate(zip(coef,(2,2,4))):
  k=h.subs(ref); f0=f.subs(sab); fu=S.diff(f,u).subs(sab); fq=S.diff(f,q).subs(sab)
  J[i,0]+=power*k**power*f0/3
  for j,var in enumerate((m,n),1):
   deriv=power*k**(power-1)*S.diff(h,var).subs(ref)*f0+k**power*(fu*S.diff(U,var).subs(ref)+fq*S.diff(Q,var).subs(ref))
   J[i,j]+=deriv/3
 W.append((h.subs(ref),U.subs(ref),Q.subs(ref),S.factor(h.subs(ref)**2*B.subs(sab))))
print("separate",W)
print("J",J)
print("D",J.det(),"float",float(J.det()))
assert J.det()==-S.Rational(7503389174998157,96228000000)

```

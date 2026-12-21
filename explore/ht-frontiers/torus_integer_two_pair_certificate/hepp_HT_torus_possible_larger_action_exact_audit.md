# Where a larger-than-shortest physical flat action could occur

For fixed torus Gram, let λ be the shortest reciprocal length and P=2πλ. This audits actual-minus-specified-real-median, not the ordinary Borel radius or imaginary lateral jump. We prove that **no strict gap above P** is possible whenever the shortest shell contains a vertical pair, or consists uniquely of a horizontal pair, or consists uniquely of the zero-a-label oblique pair. We give exact algebraic necessary conditions and an all-order analytic necessary-and-sufficient criterion for the remaining strata. No general example of a strict action gap is claimed.

## Verified protected families

**Vertical included (including ties).** Normalize Q11=1, Q=[[1,c],[c,b]]. The only zero of the vertical first prefactor is c=−5/8, and no other pair contributes at that first order. On that line vertical is shortest iff b≥5/4: k=(1,−1) gives numerator b−1/4 versus vertical 1, and completing the square bounds all |u|≥2 by 4(b−25/64)>1 when b≥5/4. At b>5/4 vertical is unique; its exact second relative coefficient is 10/9 throughout the line (use the independently replayed vertical shear formula, in which the π² term vanishes). At b=5/4 there is exactly one tied pair ±(−1,1) besides vertical. It has zero a-label. Its active b=(T,α), transverse a=(0,β) frame has T=√55/8, α=5/8, β=1 and d=(−1/T,0). Its independent exact second coefficient
`S_2=(2/27)[19+(−9α²−6αβ+15β²)/T²]`
is 56/27. Thus the combined tied second coefficient is 86/27>0. There is no hidden cancellation at vertical first-order zeros.

**Unique horizontal.** Again normalize Q11=1. It must have |c|<1/2 and b<1. For c=0 its second coefficient is −122/27, nonzero. Otherwise S_h=0 is exactly the larger root b0 of N=(24c−61)b²+(76c²−52c)b+52c³ (the smaller root is below c², because N(c²)=3c⁴(8c+5)>0). At all negative shears in this range the third coefficient on this curve is strictly negative by the exact polynomial reduction/Bernstein certificate. At positive shear the curve has only the two proven horizontal-unique segments; on the entire algebraic zero curve, with x=b/c>0, the third coefficient is −8(464x³+1761x²+1976x+676)/(27 x²(8x+5))<0. Thus arbitrary tuned horizontal zeros do not remove the first action.

**Unique zero-a-label oblique.** Orient the primitive pair so that its b-label is +1, and normalize λ=1 (only a common Gram scale is changed). Put active b=(1,α), transverse a=(0,β), d=(−1,0). The independent exact third jet, including m2, on the above S2=0 locus gives
`S_3=(8/81)[193−168(α−β)β].`
Indeed the algebraic zero condition is 24(α−β)β=19−9(α−β)², so S3≥160/27>0. Consequently this other zero-label family cannot have a strict gap even at its second-order zero. These statements are about actual modes, with the exact massless and Abel cancellation and strict farther-shell envelopes already included.

## Precise candidate strata at second order

For a unique pair with distinct nonzero absolute labels n=a·k,m=b·k, normalize λ=1 and write a=(n,A), b_source=(m,B), d=(A,−n)/(nB−mA). The exact relative S2 is 2P/[27(m−n)²(Am−Bn)], where
```
P = 15 A³ m − 6 A² B m − 15 A² B n − 9 A B² m + 6 A B² n + 9 B³ n
  + 19 A m³ − 10 A m² n − 61 A m n² + 52 A n³
  + 33 B m² n − 42 B m n² + 9 B n³.
```
This follows by symbolic expansion of the exact distinct-node endpoint formula including m2; λ normalization introduces no relative coefficient change. Setting A=0 gives the previous nonidentity test. If B≠0 and A/B=x this is B times B² times a cubic in x plus a linear polynomial in x; thus the candidate is explicit algebraic in the transverse coordinates, not a genericity heuristic. The case B=0 is covered directly by P. For opposite labels n=−m (primitive m=1), align a by sign and use aligned a=(1,A), b=(1,B), with original multiplier sign retained; the corrected full S2=(5A²+2AB−3B²−28)/18. These formulas only locate second-order zeros, not flat sectors vanishing identically.

A shortest tied shell in dimension two has two or three pairs. Any two linearly independent shortest vectors form a reciprocal lattice basis: otherwise a nonzero coset representative in the centered coefficient parallelogram with both coefficients within ±1/2 would have length strictly shorter. For such a shortest basis K of integer labels, the exact tied shape condition is Kᵀ Q⁻¹ K=λ²[[1,τ],[τ,1]], |τ|≤1/2. In the interior there are only the two basis pairs (u²+v²+2τuv>1 for any other integer direction); an endpoint adds the appropriate third sum/difference. Thus on any no-vertical tie, a necessary condition for larger action is that the finite sum of their displayed relative S2 (using the appropriate zero/repeated-label formula where needed) vanishes. This is an exact one-dimensional algebraic subproblem per lattice basis, not a proof that a root of that sum is an all-order zero.

## Exact action-gap criterion, not just a prefactor test

At fixed Q and shortest length λ choose a small common transverse p cutoff within the isolated mass-one poles, and put ξ=P/ρ, h=1/ξ. The exact localized m1 triple residue and m2 light simple residue over all pairs of this length have, after the known massless/lateral subtraction, the form
`
const · ρ² ξ² e^(−ξ) ∫_0^r exp(−p/h) p^−1/2 Φ(p,h) dp
`
up to O(exp(−(P+η)/ρ)) for some η>0, after absorbing polynomial prefactors. Here Φ is jointly analytic near (0,0) and sums **all** shortest pairs; m2 enters with h². This follows by the exact residue identity, p=sqrt(M²+y'^2)−M or its equivalent analytic variant, pairing y' signs, and retaining finite fixed strips deeper than mass one; the retained simple and triple terms are the only mass-one poles, and other reciprocal shells have a strict gap. The analytic multiplier denominators remain separated on the compact simplex and a common local p disc.

Write Φ=Σ h^j φ_j(p). Define F(p)=Σ_{j≥0} I^j[p^−1/2 φ_j(p)], I the primitive from zero. Since analytic Cauchy bounds give |φ_j|≤C H^−j on a slightly smaller p disc, the j-th term is bounded by C H^−j Γ(1/2) |p|^(j−1/2)/Γ(j+1/2). Thus F=p^−1/2 Ψ(p) with Ψ analytic in p. With a fixed cut, replacing the left density by F changes its Laplace integral only by a strict exponential gap: extend each φ_j density by zero beyond the chosen positive cutoff, use the exact whole-halfline identity for multiplication by h^j versus I^j (absolute Fubini), and sum the induced outside-cut terms. The same factorial bound with real p bounds this outside-cut sum by a polynomial times exp(Cp); the Laplace weight then gives the claimed gap. Hence the exact first action is P iff Ψ is not identically zero. If Ψ≡0 the whole first action sector really disappears and the actual correction is bounded by a strictly larger exponential action (or vanishes); conversely any nonzero Taylor coefficient of Ψ forces action P by elementary Watson asymptotics. Finite prefactor cancellation alone says nothing about this criterion, and this proof does not establish global summability of all physical sectors.

No strict-action-gap example is currently established by these results. In particular the known tuned zeros and the three exceptional convergent formal shapes do not exhibit such a gap. For remaining unique oblique strata or tied shell sums, verifying or excluding local analytic-density cancellation is the outstanding problem.

## Additional protected family: unique opposite a/b labels

The opposite-label third jet now also rules out a strict gap here. In the λ=1 frame align the two source centers a=(1,A), b=(1,B), retaining the minus sign of original a in its multiplier; the covector is d=(A,−1)/(B−A). The full third coefficient (triple groups plus m2 +8/27) simplifies on S2=0 to S3=−(8/135)[36B(A+B)+221]. If u=A+B and v=A−B, the S2 zero condition is u²+4uv=28, hence Bu=(5u²−28)/8≥−7/2. It follows that S3≤−152/27<0, exactly. Thus a possible strict action gap for a unique shortest pair is confined to the **distinct nonzero absolute labels** with the explicit cubic P=0, and the only other candidate strata are the no-vertical ties with exact summed S2=0. This completes the primitive-label audit. Below are the independent exact weighted residue replays for the zero-a-label third coefficient and the opposite-label third coefficient.

```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=6
r=s.symbols('r',positive=True); T=s.S(1)
al=s.symbols('al',real=True)
a0=2*P/T
def C(f):return {(0,0):s.sympify(f)}
def add(*args):
 o={}
 for a in args:
  for k,x in a.items():o[k]=o.get(k,0)+x
 return o
def mul2(a,b):
 o={}
 for (j,l),x in a.items():
  for (m,n),y in b.items():
   k=(j+m,l+n)
   if 2*k[0]+k[1]<=N:o[k]=o.get(k,0)+x*y
 return o
def mul(*A):
 o=C(1)
 for a in A:o=mul2(o,a)
 return o
def sc(a,b):return {k:x*b for k,x in a.items()}
def fun(a,q):
 b=dict(a);c=b.pop((0,0),s.S(0));o=C(0);pw=C(1)
 for n in range(N+1):
  coef=s.exp(c)/factorial(n) if q=='exp' else s.binomial(q,n)*c**(q-n)
  o=add(o,sc(pw,coef));pw=mul(pw,b)
 return o
h={(1,0):s.S(1)}; z={(0,1):s.S(1)}; p=mul(z,z)
u=add(C(1),p); k=fun(add(mul(u,u),sc(mul(h,h),a0**2*V)),s.Rational(1,2))
x=add(sc(k,-i),sc(h,-a0*cx));y=add(mul(z,fun(add(C(2),p),s.Rational(1,2))),sc(h,-a0*cy))
a=add(mul(x,x),mul(y,y));den=mul(a,add(a,C(4))); dinv=fun(den,-1)
dx=mul(sc(x,4),add(a,C(2)));dxx=add(sc(add(a,C(2)),4),sc(mul(x,x),8))
q=sc(k,-2*i); exp=fun(sc(mul(h,fun(add(k,u),-1)) ,-a0**2*V),'exp')
def int1(g,x,c):
  g=s.Poly(s.expand(g),x)
  if g.is_zero:return s.S(0)
  pw=[0] if c else [s.S(1)]
  for n in range(1,g.degree()+1): pw.append(s.simplify((1-n*pw[-1])/c) if c else s.S(1)/(n+1))
  return s.expand(sum(a*pw[k[0]] for k,a in g.terms()))
def moment(g,A):
  if not A:return s.simplify(s.re(int1(2*s.integrate(s.expand(g),(v,0,1-t)),t,2*P*i)))
  z=s.Poly(s.expand(g),t); rate=-2*P*i
  F=s.expand(sum((-1)**j*s.diff(g,t,j)/rate**(j+1) for j in range(z.degree()+1))) if not z.is_zero else s.S(0)
  return s.simplify(s.re(2*(int1(F.subs(t,1-v),v,-2*P*i)-int1(F.subs(t,0),v,-4*P*i))))
S2=[]
for A in (0,1):
 Icy=al if A else r
 J=add(sc(x,T*A),sc(y,Icy));D=sc(x,-1/T)
 num=sc(mul(D,J),-2); nx=add(sc(J,2/T),sc(D,-2*T*A)); nxx=C(4*A)
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 Cx=T*(1-t-2*v if A else t)
 Cy=r*t+al*(1-t-2*v) if A else al*t+r*(1-t-2*v)
 Vars=((T*T+al*al)*(1-t)+r*r*t if A else (T*T+al*al)*t+r*r*(1-t))-Cx**2-Cy**2
 for n in (1,2,3):
  parts=[]
  for j in range(n+1):
   l=n-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g,A)*s.rf(s.Rational(1,2),l)))
  print(A,n,s.simplify(sum(parts)),flush=True)
  if n==3:S2.append(sum(parts))


xx,yy=s.symbols('xx yy');ss=xx*xx+yy*yy
HH=8*xx*(xx+(al+r)*yy)/((ss+9)*(ss+4)**3)
addm2=8*(-HH/8-i*s.diff(HH,xx)/2+s.diff(HH,yy,2)/2).subs({xx:-i,yy:0})
G=s.factor(sum(S2)+addm2);print('m2',s.factor(addm2));print('full',G);print('reduced',s.factor(s.rem(s.fraction(G)[0],19-9*al**2-6*al*r+15*r**2,al)))

```

```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=6
Ay,By=s.symbols('Ay By',real=True);n=1;R=s.S(1);r=s.S(1);a0=2*P;X=s.S(1);dx0=Ay/(By-Ay);dy0=-1/(By-Ay)
def C(f):return {(0,0):s.sympify(f)}
def add(*args):
 o={}
 for a in args:
  for k,x in a.items():o[k]=o.get(k,0)+x
 return o
def mul2(a,b):
 o={}
 for (j,l),x in a.items():
  for (m,n),y in b.items():
   k=(j+m,l+n)
   if 2*k[0]+k[1]<=N:o[k]=o.get(k,0)+x*y
 return o
def mul(*A):
 o=C(1)
 for a in A:o=mul2(o,a)
 return o
def sc(a,b):return {k:x*b for k,x in a.items()}
def fun(a,q):
 b=dict(a);c=b.pop((0,0),s.S(0));o=C(0);pw=C(1)
 for n in range(N+1):
  coef=s.exp(c)/factorial(n) if q=='exp' else s.binomial(q,n)*c**(q-n)
  o=add(o,sc(pw,coef));pw=mul(pw,b)
 return o
h={(1,0):s.S(1)}; z={(0,1):s.S(1)}; p=mul(z,z)
u=add(C(1),p); k=fun(add(mul(u,u),sc(mul(h,h),a0**2*V)),s.Rational(1,2))
x=add(sc(k,-i),sc(h,-a0*cx));y=add(mul(z,fun(add(C(2),p),s.Rational(1,2))),sc(h,-a0*cy))
a=add(mul(x,x),mul(y,y));den=mul(a,add(a,C(4))); dinv=fun(den,-1)
dx=mul(sc(x,4),add(a,C(2)));dxx=add(sc(add(a,C(2)),4),sc(mul(x,x),8))
q=sc(k,-2*i); exp=fun(sc(mul(h,fun(add(k,u),-1)) ,-a0**2*V),'exp')
def moment(g):
 g=2*s.integrate(s.expand(g),(t,0,1-v))
 powers=[0]
 for j in range(1,s.degree(g,v)+1):powers.append(s.simplify((-1+j*powers[-1])/(4*i*P*n)))
 return s.simplify(s.re(sum(c*powers[int(k[0])] for k,c in s.Poly(g,v).terms())))
sums=[]
for A in (0,1):
 sgn=-1 if A else 1
 Iy=Ay if A else By
 J=add(sc(x,sgn*X),sc(y,sgn*Iy));D=add(sc(x,dx0),sc(y,dy0))
 num=sc(mul(D,J),-2); nx=sc(add(sc(J,dx0),sc(D,sgn*X)),-2); nxx=C(-4*dx0*sgn*X)
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 sy=By if A else Ay; py=Ay if A else By
 Cx=X*(1-2*v);Cy=sy*t+py*(1-t-2*v)
 Vars=X*X+sy*sy*t+py*py*(1-t)-Cx**2-Cy**2
 for order in (1,2,3):
  parts=[]
  for j in range(order+1):
   l=order-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g)*s.rf(s.Rational(1,2),l)))
  print(A,order,s.simplify(sum(parts)),flush=True)
  if order==3:sums.append(sum(parts))


print('combined m1 third',s.factor(sum(sums)))

xx,yy=s.symbols('xx yy');ss=xx*xx+yy*yy
HH=-8*(dx0*xx+dy0*yy)*((By-Ay)*yy)/((ss+9)*(ss+4)**3)
addm2=8*(-HH/8-i*s.diff(HH,xx)/2+s.diff(HH,yy,2)/2).subs({xx:-i,yy:0})
G=s.factor(sum(sums)+addm2);print('m2',s.factor(addm2));print('full',G);print('reduced at S2 zero',s.factor(s.rem(s.fraction(G)[0],5*Ay**2+2*Ay*By-3*By**2-28,Ay)))

```

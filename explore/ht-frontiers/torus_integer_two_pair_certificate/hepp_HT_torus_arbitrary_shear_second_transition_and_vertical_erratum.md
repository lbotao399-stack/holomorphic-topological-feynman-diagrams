# Exact second transition layer at arbitrary compact shear, and vertical coefficient erratum

Use Q=[[1,c],[c,b]], compact c subset of |c|<1/2, b near 1, Δ=sqrt(b−c²), λ_v=1/Δ and λ_h=√b/Δ. Set C=D−ρ²F_med, the actual-minus-specific-real-average correction. Let t0=sqrt(1−c²) and V(c,b),H(c,b)>0 be the first coefficients in the corrected offdiagonal crossover note. The normalized next orders below include both the single-mass triple residue and the m2 simple residue. All remainder statements are within compact shear intervals and do not include the three-direction endpoint.

## Independently replayed vertical and horizontal jets

For the vertical relative h² coefficient, use h=ρΔ/(2π), a=(Δ,1+c), b_source=(Δ,c), d=(−(1+c)/Δ,1) and the actual phase exp(−4πiv). The m1 exact group entries are
`
[24c²+968cΔ²−64π²c+72c+581Δ²−40π²+30]/(216Δ²),
[−24c²+968cΔ²−64π²c−72c+917Δ²−40π²−30]/(216Δ²).
`
The m2 relative coefficient is −16(1+c)/27. Thus
`S_v2=(685+904c)/108 − (40+64c)π²/(108Δ²).`
Its physical vertical multiplier at power ρ^(5/2) is V2(c,b)=π√Δ S_v2/4. This reduces to the previously independently verified exact rectangular coefficient.

For the horizontal third relative h³ term use h=ρT/(2π), T=Δ/√b, r=√b, α=(b+c)/√b and frame a=(T,α), b_source=(0,r), d=(α/(Tr),−1/r). The m1 group coefficients are
`
(−559T⁴−495T²α²−279T²r²−360α⁴−432α²r²+216r⁴)/(108T⁴),
α(−140T⁴+129T²r²+144α²r²−48r⁴)/(18T⁴r).
`
The m2 contribution is (15α+8r)/(27r), obtained directly by applying the simple-pole first Watson functional −H/8−iH_x/2+H_yy/2 to its zero-shift multiplier and multiplying by 8 to convert into triple units. There is no linear-ρ change of this multiplier under the exact inversion average. Summing at b=1 gives
`
S_h3(c,1)=−[780c⁵+1172c⁴−1200c³−2119c²+996c+1307]/(108 t0⁴).
`
The signed physical horizontal coefficient at ρ^(7/2) is J(c,b)=T^(3/2) S_h3(c,b)/8. In particular J(0,1)=−1307/864, exactly the corrected diagonal second-layer value.

The symbolic algorithm is independent of the earlier term assembly: use p=z², expand the **entire** weighted exact cubic x-residue in h,z of weights 2,1, keep even z and multiply its h^j p^l coefficient by (1/2)_l before collecting h^(j+l). Then integrate simplex polynomials by exact endpoint moments. Fixed Gaussian cutoffs and analytic pole gaps justify the same calculation with compact-uniform C¹(b) error by the earlier residue proof (including the simple-pole remainder and strict larger-action modes).

## Explicit moving-shape layer

Use s=(2π/ρ)(λ_v−λ_h)−log(1/ρ) and ℓ=log(1/ρ)+s. Inverting this exact action difference for bounded s gives
`b(c,s,ρ)=1−t0ρℓ/π + (3−c²)ρ²ℓ²/(4π²)+O(ρ³(1+|ℓ|³)).`
Write V0=V(c,1), H0=H(c,1), V20=V2(c,1), J0=J(c,1) and H_b=∂_b H(c,1). Then
`
C/[ρ^(5/2)exp(−2πλ_h/ρ)] =
V0 e^−s − H0
 + ρ[(V0ℓ/(4πt0)+V20)e^−s + (t0 H_b/π)ℓ + J0]
 + O_C¹(s)(ρ²(1+ℓ²)).
`
Here (H_b/(pisqrt{t0})=-c(260c^4+76c^3-540c^2-121c+208)/(216 t0^4)), verified by differentiating the corrected first exact horizontal coefficient. The near-tie contour gaps and the branch-fixed massless lateral matching apply unchanged; the imaginary one-sided Laplace discrepancy is O(exp(−π/(Δρ²))). If s0=log(V0/H0), ℓ0=log(1/ρ)+s0, the unique local zero moves to
`
scrit=s0+ρ[ℓ0/(4πt0)+V20/V0 +(t0 H_b/(π H0))ℓ0+J0/H0]+O(ρ²ℓ0²).
`
The older first-layer uniqueness/sign proof is not altered. Using c=0 recovers the separately checked diagonal second layer. This is an amplitude expansion for the real physical-minus-median correction, not a claim about Borel Stokes thresholds or zeros of D itself.

## Additional published vertical value to replace

At c=−5/8,b=4 (outside the two-axis compact strip, but with a unique, strictly separated vertical shortest pair), `S_v2=10/9` exactly. The previously published irrational-looking bracket at this point came from the same phase-scale issue as the old opposite-label resonance: the old vertical-zero JS replay evaluated the phases at integer coefficient differences relative to 2π, but used K=4π in its final prefactor. Multiply the degree-j phase moment output by 2^j in its ex(P). Running that single fix gives exact m1 group receipts −82/693 and +1006/693, sum 4/3; m2 −2/9 leaves 10/9. An independent direct real transverse Gaussian integration of the exact cubic pole numerically converges to these group scalars, but is not needed in the proof. The corrected positive coefficient is (π√Δ/4)(10/9); its linear shear zero curve through the first-coefficient locus is Ccrit=−5/8−5Δρ/(16π)+O(ρ²), Δ=√231/8. The prior qualitative positivity and curve direction stay true. Replace historical values in public explore/torus/vertical-first-zero-second-saddle-positive.md and explore/torus/vertical-prefactor-zero-linear-shape-crossover.md, and the corresponding vertical-zero JS/JSON receipts.

## Reproducible vertical arbitrary shear jet
```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=4
r=s.symbols('r',positive=True)
c=s.symbols('c',real=True)
a0=2*P/r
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
 for n in range(1,s.degree(g,v)+1):powers.append(s.simplify((-1+n*powers[-1])/(4*i*P)))
 return s.simplify(s.re(sum(c*powers[int(k[0])] for k,c in s.Poly(g,v).terms())))
S2=[]
for A in (0,1):
 J=add(sc(x,r),sc(y,A+c));D=add(sc(x,-(1+c)/r),y)
 num=sc(mul(D,J),-2); nx=add(sc(J,2*(1+c)/r),sc(D,-2*r)); nxx=C(4*(1+c))
 H=mul(num,dinv)
 Hx=mul(add(nx,sc(mul(H,dx),-1)),dinv)
 Hxx=mul(add(nxx,sc(mul(H,dxx),-1),sc(mul(Hx,dx),-2)),dinv)
 K=mul(H,fun(q,-3)); Kp=add(mul(Hx,fun(q,-3)),sc(mul(H,fun(q,-4)),-3))
 Kpp=add(mul(Hxx,fun(q,-3)),sc(mul(Hx,fun(q,-4)),-6),sc(mul(H,fun(q,-5)),12))
 S=mul(sc(mul(u,fun(add(C(2),p),s.Rational(-1,2)),exp),8*s.sqrt(2)), add(sc(K,i),sc(mul(h,Kp),-2),sc(mul(h,h,Kpp),-i)))
 sy=c if A else 1+c; py=1+c if A else c
 Cx=r*(1-2*v);Cy=sy*t+(1-t-2*v)*py
 Vars=r*r + sy**2*t+py**2*(1-t)-Cx**2-Cy**2
 for n in (1,2):
  parts=[]
  for j in range(n+1):
   l=n-j
   g=s.expand(S.get((j,2*l),0)).subs({cx:Cx,cy:Cy,V:Vars},simultaneous=True)
   parts.append(s.simplify(moment(g)*s.rf(s.Rational(1,2),l)))
  print(A,n,s.factor(sum(parts)),flush=True)
  if n==2:S2.append(sum(parts))

print('S2 full=',s.factor(sum(S2)-16*(1+c)/27))

```

## Reproducible horizontal arbitrary shear third jet
```python
import sympy as s
from math import factorial
P=s.pi;i=s.I
cx,cy,V,v,t=s.symbols('cx cy V v t',real=True)
N=6
r,T=s.symbols('r T',positive=True)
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
 J=add(sc(x,T*A),sc(y,Icy));D=add(sc(x,al/(T*r)),sc(y,-1/r))
 num=sc(mul(D,J),-2); nx=add(sc(J,-2*al/(T*r)),sc(D,-2*T*A)); nxx=C(-4*al*A/r)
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

x,y=s.symbols('x y');q=x*x+y*y
H=-8*(al*x/(T*r)-y/r)*(T*x+(al+r)*y)/((q+9)*(q+4)**3)
m2=8*(-H/8-i*s.diff(H,x)/2+s.diff(H,y,2)/2).subs({x:-i,y:0})
print('third_m2=',s.factor(m2));print('third_full=',s.factor(sum(S2)+m2))

```


# Symmetric four-terminal full definite amplitude: exact order-four inhomogeneous and order-five homogeneous ODE

Here the physical holomorphic pins are \(x=-1,y=1,r=0,z_4=i\sqrt\eta\), \(\eta>0\), and all real/topological pin coordinates zero. The graph is the same four-terminal mixed scalar fan with two direct edges, one two-edge path to \(r\) and two to \(z_4\). Strip the canonical Gaussian/orientation prefactor: the actual leading source coefficient is \(3\pi J(\eta)/32\), with
\[
J(\eta)=\int_{\Delta_3}\frac{\sqrt{pq/s}}{Q_4}\,dp\,dq\,dt.
\]
The full-support positive reconstruction is \(J(\eta)=\int_0^\infty C(h)/(h+\eta)\,dh\), with the two compact cut cycles on \((0,1)\) and \((1,\infty)\) described in [the companion derivation](MIXED_FOUR_TERMINAL_FULL_PERIOD_RECONSTRUCTION.md). Define \(T(z)=-J(-z)\); positive Euclidean \(\eta\) corresponds to \(z<0\).

## Exact cut operator and full equation

Set
\[
\begin{aligned}
N_0(h)&=h^4+29h^3+6h^2+44h-8,\\
N_1(h)&=-h(h-1)(h^3+27h^2-54h+98),\\
N_2(h)&=h^2(h-1)^2(95h^2+287h-94),\\
N_3(h)&=48h^3(h-1)^2(2h^2+3h-4),\\
N_4(h)&=16h^4(h-1)^3(h+2),\qquad L=\sum_{j=0}^4 N_j(h)D_h^j .
\end{aligned}
\]
These come from exact cyclic elimination of normalized cut rows of the genus-two Gauss–Manin connection. After descending even/odd coefficients in \(w=\sqrt h\), the script below verifies the relation identically in all twelve coordinates. It applies on both intervals; no inference from samples or from one cut cycle is used.

The new definite equation is
\[
\boxed{\,L(z,D_z)\,T(z)=\pi\left(\frac23-\frac{43}6z+\frac12z^2-4z^3\right).\,}
\]
In physical \(\eta\), put \(L_\eta=\sum_j(-1)^jN_j(-\eta)D_\eta^j\) and \(R(\eta)=24\eta^3+3\eta^2+43\eta+4\). Then \(L_\eta J=-\pi R/6\). In particular
\[
\boxed{\ (R D_\eta-R')\circ L_\eta\,J=0\ }
\]
is an explicit **order-five homogeneous ODE with rational coefficients** for the full physical amplitude. No minimality claim is made, and this is distinct from the ambient rank-eleven GKZ system (whose principal discriminant contains the physical planar locus).

## Threshold and transform audit

There is no leftover delta at \(h=0\): every \(N_j\) vanishes to order at least \(j\) there. At \(h=1\) the worst deficit \(j-\operatorname{ord}_{h=1} N_j\) is only one. The density \(C\) is continuous there. To see this directly, its nonnegative general density contains
\((h-B)_+^{3/2}/(h-M^2)^{5/2}\), interpreted as zero outside \(B<h\), which on this domain is at most \(1/Q_3\) with \(Q_3=B-M^2\). The weight \(\sqrt{PQ/S}/Q_3\) is integrable: near either \(P\)- or \(Q\)-vertex, \(Q_3\) is bounded below by a constant times the sum \(v\) of the two small coordinates, and the weight has only an angular inverse square root in their ratio; the radial measure supplies \(v\,dv\). Near the \(S\)-vertex the square-root numerator itself is \(O(v)\). Dominated convergence then proves continuity at \(h=1\).

The distribution \(LC\) can only be supported at the thresholds, because the exact period identity holds on each interval. At zero, testing with a cutoff localized at scale \(\epsilon\) incurs bounded \(\partial_h^j(N_j\phi\chi_\epsilon)\), so local \(L^1\) makes the defect tend to zero. At one apply the same estimate to \(C-C(1)=o(1)\); the worst bound is \(O(\epsilon^{-1})\) on a support of length \(O(\epsilon)\), still tending to zero. The subtracted constant contributes a smooth \(L\) image, whose localized test also tends to zero. Hence \(LC=0\) on the entire real line after extending \(C=0\) below zero.

For finite support the Cauchy transform intertwines \(D_h\) with \(D_z\) exactly, and multiplication by a degree-\(k\) polynomial in \(h\) with the same polynomial in \(z\) modulo a polynomial in \(z\) of degree at most \(k-1\). This is just integration by parts and polynomial division. Truncate \(C\) smoothly at large \(h\), apply this identity, and take \(D_z^8\) to kill all polynomial corrections. In the limit the distribution pairing with the eighth derivative of the Cauchy kernel and the adjoint of \(L\) is absolutely convergent, since \(C=O(1/h)\) and \(\deg N_j\le8\). Cutoff-derivative terms vanish by the same decay. Thus \(D_z^8 LT=0\). Moreover along \(z\to-\infty\), \(D_z^j T=O(\log|z|/|z|^{j+1})\) and \(\deg N_j=4+j\); therefore the residual \(LT\) is a polynomial of degree at most three.

## Determination of the four exact residual coefficients

### Two finite moments at the pin-collision endpoint

At \(\eta=0\) combine \(s,t\) into the single root ratio \(u=s+t\), and write \(p=(1-u)v,\ q=(1-u)(1-v)\). Then
\[
Q_0=(1-u)[1-(1-u)(2v-1)^2],\qquad
\int_0^u s^{-1/2}\,dt=2\sqrt u .
\]
Set \(R_0=1-u\). The one-dimensional semicircle integral is
\[
F_0(R_0)=\int_0^1\frac{\sqrt{1-y^2}}{1-R_0 y^2}\,dy
=\frac{\pi}{2R_0}(1-\sqrt u).
\]
The \(v\) integral is half this expression by \(y=2v-1\). Combining the \(p,q\) change of variables with the first formula gives
\[
J(0)=\frac\pi2\int_0^1 u^{1/2}(1-\sqrt u)\,du=\frac\pi{12}.
\]
For the first derivative use \(\partial_\eta Q=t(1-t)\) and differentiate the positive full simplex integral at \(\eta=0^+\); the resulting finite upper integrability is shown by the following computation:
\[
\int_0^u s^{-1/2}t(1-t)\,dt
   =\frac43u^{3/2}-\frac{16}{15}u^{5/2}.
\]
Now the semicircle integral with denominator squared is \(\partial_{R_0}(R_0 F_0)=\pi/(4\sqrt u)\), again with half for the \(v\) integral. The two factors of \(1-u\) in numerator/Jacobian cancel \(Q_0^2\). Hence
\[
J'(0)=-\frac\pi8\int_0^1\left(\frac43u-\frac{16}{15}u^2\right)\,du=-\frac{7\pi}{180}.
\]
The dominated differentiation follows because the absolute first derivative at any \(\eta>0\) is bounded pointwise by the now finite integral at \(\eta=0\).

### Low-\(z\) singular coefficient and indicial cancellation

From the exact lower clip formula, \(C(h)=c_2 h^2+O(h^3)\) analytically near \(h=0^+\), where \(c_2=\operatorname B_{\Delta}(3/2,3/2,5/2)=2\pi/315\). For the Stieltjes integral, subtract \(C(z)\) in the local numerator near \(h=0\); the remaining quotient is analytic and the cut term gives \(C(z)\log(-z)\). Therefore
\[
T(z)=-\frac{\pi}{12}-\frac{7\pi}{180}z+a_2 z^2
 +\frac{2\pi}{315}z^2\log(-z)+O(z^3\log(-z)).
\]
The residual expansion can be differentiated termwise here since it comes from analytic plus analytic-times-log germs. The indicial polynomial of \(L\) at zero is
\[
I_0(\sigma)=-2(\sigma-2)(\sigma+2)(4\sigma-1)(4\sigma+1).
\]
Thus the unknown regular \(a_2\) drops out of the first three Taylor coefficients of \(LT\). Direct exact substitution gives \(2\pi/3,-43\pi/6,\pi/2\).

### High-\(z\) highest coefficient and second indicial cancellation

From the exact upper support formula, \(C(h)=(2\pi/15)h^{-1}+O(h^{-2})\). This coefficient is the simplex Dirichlet mass \(\operatorname B_\Delta(3/2,3/2,1/2)\), since both nonconstant ratios tend uniformly to one after the power \(h^{-1}\) is factored. Subtract this leading tail on \(h>1\) in the Stieltjes integral; the remaining function is integrable and grows at most logarithmically in its truncated first moment. Consequently along \(z\to-\infty\),
\[
T(z)=\frac{(2\pi/15)\log(-z)+b}{z}
       +O(\log|z|/|z|^2)
\]
with the corresponding differentiated errors through order four. This follows directly by estimating the difference of \((z-h)^{-j-1}\) and \(z^{-j-1}\) after subtracting the integrable tail. The indicial polynomial from the highest coefficients of \(L\) is \(I_\infty(\sigma)=(\sigma-1)(\sigma+1)(4\sigma-1)(4\sigma+1)\); its zero at \(-1\) removes both the logarithmic leading term after common cancellation and the unknown constant \(b/z\). The highest polynomial residual coefficient is \((2\pi/15)I_\infty'(-1)=-4\pi\). This determines the remaining cubic term and completes the proof.

## Exact and independent numerical replays

The first replay computes the exact order-four cut operator, verifies the relation in twelve rational coordinates, computes the two indicial polynomials, and hard-checks the entire polynomial residual. The second uses direct positive three-variable Gauss–Jacobi evaluation of the **full Euclidean** differentiated simplex integral, not the cut, to cross-check the resulting inhomogeneous equation at \(\eta=1/4,1,2\). At 256 nodes per dimension the absolute discrepancies are approximately \(2.5\cdot10^{-8},9.3\cdot10^{-8},3.5\cdot10^{-7}\), respectively; the analytic proofs, not the quadrature, establish exactness.

```python
import sympy as s
from itertools import combinations
x,w=s.symbols('x w')
K=s.QQ.frac_field(w)
PP=lambda f:s.Poly(f,x,domain=K)
d=(-1,1,0);u=[(w-di)/(w+di) for di in d]
f=PP(x*(x-1)*s.prod(x+z for z in u))
fd=PP(s.diff(f.as_expr(),w))
inv=f.diff().invert(f)
G=s.zeros(4,4)
for j in range(4):
 R=-PP(x**j)*fd/2;U=(-2*R*inv).rem(f)
 V=(R-U.diff()*f+U*f.diff()/2).exquo(f)
 for i in range(4):G[j,i]=V.nth(i)
W=s.zeros(2,4)
R0=(x+u[0])*(x+u[1])*(x-1)**2/x**2
for j in range(2):
 R=s.cancel(x**j*R0)
 for m in (2,1):
  exact=s.cancel(f.diff().as_expr()/(2*x**m)-m*f.as_expr()/x**(m+1))
  fac=s.limit(x**m*R,x,0)/s.limit(x**m*exact,x,0)
  R=s.cancel(R-fac*exact)
 RP=PP(R)
 for i in range(4):W[j,i]=RP.nth(i)
pairs=list(combinations(range(4),2));M=s.zeros(6,6)
for idx,(i,j) in enumerate(pairs):
 for k in range(4):
  if k!=j:
   pair=tuple(sorted([k,j]));M[idx,pairs.index(pair)]+=(1 if k<j else -1)*G[i,k]
  if i!=k:
   pair=tuple(sorted([i,k]));M[idx,pairs.index(pair)]+=(1 if i<k else -1)*G[j,k]
g=[(w+d[i])*s.prod(1-u[i]/u[j] for j in range(3) if j!=i) for i in range(3)]
scale=1/(s.prod(1+v for v in u)*g[0]*g[1])
gamma=s.Matrix([[s.cancel(scale*(W[0,i]*W[1,j]-W[1,i]*W[0,j])) for i,j in pairs]])
M=M.applyfunc(s.cancel)
def todom(x):return K.from_sympy(x)
Md=[[todom(M[i,j]/(2*w))for j in range(6)]for i in range(6)]
vv=[todom(x) for x in gamma]
wr=todom(1/(2*w)); Wgen=K.gens[0]
A=[vv]
for i in range(7):
 vv=[vv[j].diff(Wgen)*wr+sum(vv[k]*Md[k][j] for k in range(6)) for j in range(6)]
 A.append(vv)
h=s.symbols('h'); KH=s.QQ.frac_field(h); h0=KH.gens[0]
def neg(v):
  def p(p):return p.ring.from_dict({k:(-1)**k[0]*a for k,a in p.to_dict().items()})
  return K.field.new(p(v.numer),p(v.denom))
def toh(v):
  assert all(k[0]%2==0 for k in list(v.numer.to_dict())+list(v.denom.to_dict()))
  p=lambda u: KH.field.ring.from_dict({(k[0]//2,):a for k,a in u.to_dict().items()})
  return KH.field.new(p(v.numer),p(v.denom))
AA=[[toh((v+neg(v))/2) for v in row]+[toh((v-neg(v))/(2*Wgen)) for v in row] for row in A]
for z0 in (9,10,17):
  AR=s.Matrix([[v.as_expr().subs(h,z0) for v in row] for row in AA])
  print('specialization',z0,[AR[:k,:].rank() for k in range(1,len(AA)+1)],flush=True)
r0=s.Matrix([[v.as_expr().subs(h,9) for v in row] for row in AA])
piv=r0[:4,:].rref()[1]
print('pivots',piv,flush=True)
rows=[[AA[i][j] for i in range(4)]+[AA[4][j]] for j in piv]
for i in range(4):
  k=next(k for k in range(i,4) if rows[k][i]); rows[i],rows[k]=rows[k],rows[i]
  z=rows[i][i];rows[i]=[v/z for v in rows[i]]
  for k in range(4):
    if k!=i:
      z=rows[k][i];rows[k]=[v-z*u for v,u in zip(rows[k],rows[i])]
coef=[-row[-1] for row in rows]+[KH.one]
assert all(sum(coef[i]*AA[i][j] for i in range(5))==0 for j in range(12))
expr=[v.as_expr() for v in coef]
den=s.lcm([s.denom(v) for v in expr])
N=[s.factor(s.cancel(v*den)) for v in expr]
print('degrees',[s.degree(v,h) for v in N])
for j,n in enumerate(N): print(j,n)


assert [s.degree(v,h) for v in N]==[4,5,6,7,8]
def val(P,a):
 j=0
 while P.subs(h,a)==0:P=s.cancel(P/(h-a));j+=1
 return j
assert [max(j-val(p,a) for j,p in enumerate(N)) for a in (0,1)]==[0,1]
sig=s.symbols('sigma')
fall=lambda j:s.prod(sig-i for i in range(j))
I0=s.factor(sum(s.Poly(N[j],h).nth(j)*fall(j) for j in range(5)))
Ii=s.factor(sum(s.Poly(N[j],h).LC()*fall(j) for j in range(5)))
assert I0.subs(sig,2)==0 and Ii.subs(sig,-1)==0 and s.diff(Ii,sig).subs(sig,-1)==-30
T=-s.Rational(1,12)-s.Rational(7,180)*h+s.Rational(2,315)*h**2*s.log(h)
exp=s.expand(sum(N[j]*s.diff(T,h,j) for j in range(5)))
small=sum(exp.coeff(h,j)*h**j for j in range(3))
P=s.expand(small-4*h**3)
assert P==s.Rational(2,3)-s.Rational(43,6)*h+h*h/2-4*h**3
print('L T / pi =',P)
print('thresholds, indicial polynomials and exact physical RHS all verified')

```

```python
import numpy as np
from scipy.special import roots_jacobi
from math import pi,factorial
def rule(a,b,n):
 x,w=roots_jacobi(n,b-1,a-1)
 return (x+1)/2,w/w.sum()
def moments(eta,n):
 Tv,Tw=rule(1,3.5,n); S,Sw=rule(.5,3,n); V,Vw=rule(1.5,1.5,n)
 W=Sw[:,None]*Vw[None,:]; gg=(2*V[None,:]-1)**2
 ans=np.zeros(5)
 for t,wt in zip(Tv,Tw):
  U=(1-t)*(1-S[:,None]); k=t*(1-t)
  Q=U+eta*k-U*U*gg
  r=k/Q; val=W/Q
  for j in range(5):
   ans[j]+=wt*val.sum()
   val=val*r
 return (4*pi/105)*ans
def coeff(z):
 return [z**4+29*z**3+6*z*z+44*z-8,-z*(z-1)*(z**3+27*z*z-54*z+98),z*z*(z-1)**2*(95*z*z+287*z-94),48*z**3*(z-1)**2*(2*z*z+3*z-4),16*z**4*(z-1)**3*(z+2)]
for eta in [.25,1,2]:
 target=-pi*(24*eta**3+3*eta**2+43*eta+4)/6
 for n in (64,128,256):
  mu=moments(eta,n)
  actual=sum(mu[j]*factorial(j)*a for j,a in enumerate(coeff(-eta)))
  print(eta,n,format(actual,'.15g'),format(target,'.15g'),format(actual-target,'.6g'))
 assert abs(actual-target)<.0001

```

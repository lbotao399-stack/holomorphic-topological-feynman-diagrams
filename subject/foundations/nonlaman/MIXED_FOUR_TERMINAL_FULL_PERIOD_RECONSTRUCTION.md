
# Full-support compact periods and reconstruction of the full definite four-terminal fan

This note closes a gap between the exact **full Euclidean** series/GKZ representation and its period descriptions above the largest threshold. It concerns the same physical four-terminal mixed fan and leading source coefficient. The graph prefactor and normalization are unchanged from [the companion proof](MIXED_FOUR_TERMINAL_DEFINITE_GKZ_SERIES.md). No new nonclassicality assertion is drawn from a cut alone here; the earlier monodromy theorem rests on the full geometry function and an explicit branch jump.

## Each support interval has a compact Kummer cycle

Write the physical pins as distinct collinear \(d_1,d_2,d_3\in\mathbb R\) and \(z_4=i\sqrt\eta\), \(\eta>0\), with zero topological pin coordinates. Put \((p,q,s)=(1-t)(P,Q,S)\) for the three base barycentric weights, and
\[
B=\sum d_i^2P_i,\quad M=\sum d_i P_i,\quad Q_3=B-M^2.
\]
The projective denominator is \(Q_4=t(1-t)[\eta+M^2+Q_3/t]\). Define \(h= M^2+Q_3/t\); for each interior triple of normalized base barycentrics this maps the open \(t\) interval monotonically to \(h>B\). Absolute positivity of the original integrand at \(\eta>0\) allows Tonelli. The exact full reconstruction is
\[
J_4(\eta)=\int_{h_{\min}}^\infty \frac{C_h(d)}{h+\eta}\,dh,\qquad h_{\min}=\min_i d_i^2,
\]
where
\[
C_h(d)=\int_{\Omega_h}
 \sqrt{P Q/S}\ \frac{(h-B)^{3/2}}{(h-M^2)^{5/2}}\,dP\,dQ,\quad
\Omega_h=\{P,Q,S\ge0,\quad P+Q+S=1,\quad B<h\}.
\]
For \(h\le h_{\min}\) the cut is zero. The integral converges as a Stieltjes transform by the finite positive original simplex integral, so splitting at the finitely many thresholds is legitimate without additional regulators.

For **every** \(h>h_{\min}\) away from the thresholds \(d_i^2\), the base region is a polygon. Its edges are among \(P=0,Q=0,S=0,L_0=h\Sigma-\sum_i d_i^2P_i=0\). All those edges lie on the Kummer branch divisor; that is the key point even when the polygon is not the whole simplex. The two polar branch lines \(L_\pm=\sqrt h\,\Sigma\pm \sum_i d_iP_i\) are disjoint from its closure. Indeed \(h-M^2=(h-B)+Q_3>0\) unless \(B=h\) and \(Q_3=0\) simultaneously; the latter would require an original coordinate vertex with \(h=d_i^2\), excluded. Therefore lifting the two sides and gluing along branch edges gives a compact real cycle (caps in exceptional rational curves at any polygon corners, exactly as for the full triangle). The meromorphic form and the holomorphic form used earlier stay regular near this cycle. The density \(C_h\) is half the period over that compact cycle, not a relative open-end contribution. Between thresholds the polygon and its caps give a flat transported homology class modulo exceptional algebraic cycles, and the same genus-two connection with algebraic coefficients is valid across that entire interval. The normalized branch parameters \(u_i=(\sqrt h-d_i)/(\sqrt h+d_i)\) may now be negative, but they are finite, nonzero and pairwise distinct away from the thresholds and never equal \(-1\); hence the six branch points remain distinct. The formula “two adjacent root intervals” supplied previously is only automatic for \(h>\max d_i^2\); lower polygons can be represented by analytic continuation of the compact cycles without asserting that same real ordering.

Thus the full Euclidean amplitude has an exact **one-dimensional Cauchy transform of piecewise compact periods** of the same explicit Gauss–Manin system, with the physical cycles specified by elementary clipped polygons. This is not an assertion that the additional Cauchy transform is itself a finite product of genus-two periods or has the same Picard–Fuchs order.

## Symmetric clip: two explicit interval-product charts

For \(d=(-1,1,0)\), the only internal threshold is \(h=1\), with lower support endpoint 0. At \(0<h<1\), \(B=P+Q<h\) and \(M=Q-P\). Set \(P=hX,Q=hY\) to obtain the exact compact positive formula
\[
C_h=h^2\int_{X,Y\ge0,\ X+Y\le1}
 \frac{\sqrt{XY}(1-X-Y)^{3/2}}
      {\sqrt{1-h(X+Y)}[1-h(X-Y)^2]^{5/2}}\,dX\,dY .
\]
In particular \(C_h=(2\pi/315)h^2+O(h^3)\) by a Dirichlet integral. At \(h>1\) the full-simplex cut formula applies, with \(C_h=O(h^{-1})\). At exactly \(h=1\) there is an integrable boundary degeneration; this single point does not need to be included in either period chart.

One can choose adjacent real roots explicitly also on the lower interval in this symmetric case. Put \(w=\sqrt h\), \(u_1=(w+1)/(w-1)<-1,\ u_2=(w-1)/(w+1)\in(-1,0),\ u_3=1\). In the monic quadratic chart of the cut connection note, the polygon maps exactly to the product of intervals
\[
\xi_1\in(-u_2,1), \qquad \xi_2\in(1,-u_1).
\]
Indeed \(F(0)>0\), \(F(-u_2)>0\), \(F(-u_1)>0\), \(F(1)<0\) by the evaluation formulas and signs of \(\gamma_i,C_1\). These signs are also sufficient for the two roots to lie in the indicated open intervals and for the plane point to satisfy \(P,Q,S>0,B<h\) (the remaining \(F(-1)>0\) follows since \(-1\) lies below both roots). The determinant formula therefore persists with the original \(\phi_j\) on these new adjacent intervals; use \(1/(|V_\Pi|\gamma_1\gamma_2)\) for the positive normalization, since \(V_\Pi<0\) here and \(\gamma_1,\gamma_2>0\). The two factors of \(R(\xi)\) have the expected same negative sign on both intervals, so the resulting determinant density is positive. This is the same geometric period with a genuinely different compact cycle, not the upper interval formula reused beyond its domain.

## Independent full Cauchy-transform reconstruction

For the symmetric physical four-terminal example \(\eta=1\), an independent full reconstruction integrates the lower clip and upper simplex separately. For \(0<h<1\), let \(r=X+Y\) and \(v=X/(X+Y)\), with independent beta laws \(\operatorname B(3,5/2)\) and \(\operatorname B(3/2,3/2)\). Then the lower density is
\[
C_h=\frac{2\pi}{315}h^2 E\left[(1-hr)^{-1/2}\big(1-hr^2(2v-1)^2\big)^{-5/2}\right].
\]
For \(h>1\), put \(z=1/h\) and use \(S\sim\operatorname B(1/2,3),v\sim\operatorname B(3/2,3/2)\), independent. The upper Cauchy-transform integral after \(z\) substitution is
\[
\frac{2\pi}{15}\int_0^1\frac{dz}{1+\eta z}
 E\left[\frac{(1-z(1-S))^{3/2}}{(1-z(1-S)^2(2v-1)^2)^{5/2}}\right].
\]
Thus ordinary positive tensor Gauss–Jacobi rules give independent numerical verification of the **entire** transform without evaluating a principal value. Orders \(32,64,96,128\) tend to normalized \(J_4/(4\pi/105)\) values \(1.593473136744,\ 1.593481702379,\ 1.593482191998,\ 1.593482276260\), in agreement with the independently certified exact Euclidean interval from the positive Horn series once converged enough. At the top displayed order the lower and upper pieces are approximately \(0.006868034985076\) and \(0.1838394778806\). These quadratures are cross-checks; the exact identity is the positive Stieltjes change of variables above.

## Replays

Independent exact-period representation vs direct positive clip quadrature at \(h=1/4,1/2,9/10\); values \(0.00142339781802984431833953\ldots\), \(0.00672108703813893947455078\ldots\), \(0.0338415706682323892178317\ldots\):

```python
import mpmath as m
m.mp.dps=32
for h in map(m.mpf,['.25','.5','.9']):
 w=m.sqrt(h); d=(-1,1,0); u=[(w-di)/(w+di) for di in d]; V=m.fprod(1+v for v in u)
 gam=[(w+d[i])*m.fprod(1-u[i]/u[j] for j in range(3) if j!=i) for i in range(3)]
 R=lambda x:(x+u[0])*(x+u[1])*(x-1)**2/x**2
 def perf(j,L,H,other):
  def ff(t):
   x=L+(H-L)*m.sin(t)**2
   return 2*x**j*R(x)/m.sqrt(abs(m.fprod(x-z for z in other)))
  return m.quad(ff,[0,m.pi/2])
 A=[perf(j,-u[1],1,[-1,0,-u[0]]) for j in (0,1)]
 B=[perf(j,1,-u[0],[-1,0,-u[1]]) for j in (0,1)]
 val=(A[0]*B[1]-A[1]*B[0])/(abs(V)*gam[0]*gam[1])
 def outer(s):
  def inner(t):
   X=s*t;Y=s*(1-t)
   return s*s*m.sqrt(t*(1-t))*(1-s)**m.mpf('1.5')/(m.sqrt(1-h*s)*(1-h*(X-Y)**2)**m.mpf('2.5'))
  return m.quad(inner,[0,.5,1])
 check=h*h*m.quad(outer,[0,.5,1])
 assert abs(val-check)<m.mpf('1e-29')
 print(h,m.nstr(val,24))

```

Complete transform reconstruction with separate lower and upper contributions:

```python
import numpy as np
from scipy.special import roots_jacobi
from math import pi
def rule(a,b,n):
 z,q=roots_jacobi(n,b-1,a-1);return (z+1)/2,q/q.sum()
def reconstruct(n,eta=1):
 hv,ph=rule(1,1,n); s,ps=rule(.5,3,n); v,pv=rule(1.5,1.5,n); r,pr=rule(3,2.5,n)
 H=hv[:,None,None]; Y=2*v[None,None,:]-1
 R=r[None,:,None]
 low=(2*pi/315)*np.einsum('i,j,k,ijk',ph,pr,pv,H**2/((eta+H)*np.sqrt(1-H*R)*(1-H*(R*Y)**2)**2.5))
 B=1-s[None,:,None]
 high=(2*pi/15)*np.einsum('i,j,k,ijk',ph,ps,pv,(1-H*B)**1.5/((1+eta*H)*(1-H*(B*Y)**2)**2.5))
 return low,high,low+high
for n in (32,64,96,128):
 l,r,q=reconstruct(n)
 print(n,format(l,'.13g'),format(r,'.13g'),format(q,'.13g'),format(q/(4*pi/105),'.13g'))
assert 1.59347863848<q/(4*pi/105)<1.59348452993

```

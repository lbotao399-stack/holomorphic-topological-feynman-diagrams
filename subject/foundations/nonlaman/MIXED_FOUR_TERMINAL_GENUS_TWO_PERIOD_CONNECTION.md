
# Explicit genus-two Gauss–Manin and primitive rank-five system for the four-terminal cut

This note provides an evaluable cut connection with algebraic period coefficients and initial data, complementary to the **full definite** simplex GKZ system and positive series in [the companion proof](MIXED_FOUR_TERMINAL_DEFINITE_GKZ_SERIES.md). The cut connection is not asserted to be the whole Cauchy-transform amplitude's scalar ODE. It concerns the physical four-terminal graph and asymmetric squared-height geometry in [the asymmetric cut proof](MIXED_FOUR_TERMINAL_GENUS_TWO_MONODROMY.md).

## Cut as determinant of two adjacent genus-two periods, with checked normalization

Write \(h=w^2>\max_i d_i^2\), \(u_i=(w-d_i)/(w+d_i)>0\), all distinct, and set
\[
U=\prod_i u_i,\quad V_\Pi=\prod_i(1+u_i),\quad
l_i=w+d_i,\quad
\gamma_i=l_i\prod_{j\ne i}(1-u_i/u_j),\quad C_1=V_\Pi/(2wU).
\]
In the projective simplex coordinates \(p_i=(P,Q,S)\) of the cut, consider the quadratic
\[
F(X)=\sum_i p_i l_i\prod_{j\ne i}(1+X/u_j).
\]
Its evaluations are \(F(0)=L_+\), \(F(1)=C_1 L_0\), \(F(-u_i)=\gamma_i p_i\), and its leading coefficient is \(L_-/U\). Work on the chart where this leading coefficient is one, and put \(F(X)=(X-\xi_1)(X-\xi_2)\). If \(b_1<b_2<b_3\) are the sorted roots \(-u_i\), the open positive simplex maps bijectively to the open product \((b_1,b_2)\times(b_2,b_3)\), with labelled \(\xi_1<\xi_2\). Indeed \(F(-u_i)\) has the alternating signs of the \(\gamma_i\)'s (positive, negative, positive in sorted root order); a monic quadratic with this sign pattern has exactly those two roots. Conversely such roots have this sign pattern and yield positive coordinates on division by \(\gamma_i\).

Define the genus-two representative and two second-kind differentials by
\[
f(X)=X(X-1)\prod_i(X+u_i),\qquad Y^2=f(X),\qquad
\phi_j(X)=X^jR(X)\frac{dX}{Y},\quad
R(X)=\frac{(X+u_1)(X+u_2)(X-1)^2}{X^2},\quad j=0,1 .
\]
Write \(A_j\) and \(B_j\) for the real interval values of \(\phi_j\) over the first and second adjacent intervals, replacing \(Y\) in both by \(\sqrt{|f|}>0\). Then the exact positive scalar cut is
\[
C_h=\frac{A_0B_1-A_1B_0}{V_\Pi\,\gamma_1\gamma_2}.
\]
These intervals double to compact cycle periods up to their sheet factors; \(f>0\) on the first interval and \(f<0\) on the second. This convention accounts for orientation without hiding an \(i\) in the reported real cut.

Here is the normalization derivation. Let \(G\) take \(p_i\) to the coefficient vector of \(F\) in the order \(1,X,X^2\). The evaluation matrix at \(-u_i\) times \(G\) is diagonal with entries \(\gamma_i\), so \(|\det G|^{-1}=|\Delta_u|/|\Gamma_\gamma|\), where \(\Delta_u=\prod_{i<j}(u_j-u_i)\), \(\Gamma_\gamma=\prod_i\gamma_i<0\). The projective form in the monic chart supplies the root Jacobian \(|\xi_2-\xi_1|\). The branch square becomes
\[
PQS L_0L_+L_-=\frac{U}{C_1\Gamma_\gamma}\,f(\xi_1)f(\xi_2),
\]
while the rational multiplier \(P Q L_0^2/(L_+L_-)^2\) contributes \(R(\xi_1)R(\xi_2)/(\gamma_1\gamma_2 C_1^2U^2)\). Since \(|\Gamma_\gamma|=|\Delta_u|^2(2w)^3/(U^2 V_\Pi)\), these factors simplify to the displayed \(1/(V_\Pi\gamma_1\gamma_2)\). The \(\xi_2-\xi_1\) factor gives the antisymmetric determinant, not a sum of products. Its sign combines with the geometric sign of \(\gamma_1\gamma_2\) to give the known positive simplex cut.

## Algebraic reduction of the cut differentials

For \(d^i(X)=X^i dX/Y\), \(i=0,1,2,3\), all \(\phi_j\) reduce to elementary rational combinations of these four period differentials. The only rational pole of \(X^jR(X)\) is at zero, of order at most two. Use
\[
d(Y/X^m)=
 \left[\frac{f'}{2X^m}-\frac{m f}{X^{m+1}}\right]\frac{dX}{Y},\qquad m=2,1.
\]
The leading Laurent coefficient for this exact differential is \((1/2-m) f'(0)\ne0\) times \(X^{-m}\); subtract its multiple sequentially at \(m=2,1\). The remaining numerator is a polynomial of degree at most three, defining two rows \(W_{ji}\) of algebraic functions of \(u_i\). The exact terms integrate to zero on each interval as well as on the doubled periods, because all interval endpoints are nonzero roots of \(f\) and \(Y\) vanishes there.

The four \(d^i\) are standard compact de Rham basis forms: they are of the second kind, with only possible poles at the single branch point at infinity. If a linear combination were exact, its primitive could have at most order-three pole only at infinity. Every function regular on the affine model is polynomial in \(X,Y\), with pole orders 2 and 5 at infinity; hence such a primitive would be in the span of \(1,X\), whose derivative cannot equal a nonzero polynomial times \(dX/Y\). Thus the four classes are independent and span by dimension.

## Gauss–Manin and primitive wedge equations

On any differentiable algebraic path of parameters let the dot mean differentiation with respect to the chosen path parameter. All algebra is over the coefficient field of that path. For each \(j\), set \(R_j=-X^j\dot f/2\). Compute the polynomial \(U_j\) of degree \(<5\) by
\[
U_j\equiv -2R_j/f'\pmod f .
\]
The inverse of \(f'\) exists because the branch points are simple. Then
\[
G_j=\frac{R_j-U_j'f+\tfrac12U_j f'}{f}
\]
is a polynomial of degree at most three (the monic \(f\) has parameter-independent leading coefficient). This gives the exact equality
\[
\partial d^j=d(U_j/Y)+G_j(X)\frac{dX}{Y}.
\]
Consequently the period matrix \(P\) with rows \(d^i\) and columns any fixed pair of transported compact cycles (or the corresponding constant-phase half-periods) satisfies \(\dot P=GP\), with \(G_{ji}=[X^i]G_j\). The six minors of \(P\) satisfy its exterior-square connection. The actual cut is the known algebraic scale times \(\det(WP)\), without an unresolved coefficient choice.

For an explicit primitive-rank-five implementation, let \(f=X^5+c_4X^4+c_3X^3+\cdots\). With a common cup pairing convention, the independent nonzero entries of the skew cup matrix \(J\) for the basis \(d^i\) are
\[
J_{03}=4/3,\qquad J_{12}=4,\qquad J_{13}=-8c_4/3,\qquad J_{23}=4c_3/3.
\]
They follow from the local residue \(\operatorname{Res}[(\int d^i)d^j]\) at infinity, with \(X=z^{-2}\), \(Y=z^{-5}\sqrt{1+c_4 z^2+c_3 z^4+\cdots}\). The primitive subspace of the exterior square is the kernel of contraction by this pairing. Use the five moving basis vectors \(e_i\wedge e_j-(J_{ij}/J_{03})e_0\wedge e_3\) for pairs other than \(03\). Differentiate them using the wedge of \(G\) and the ordinary derivative of each algebraic \(J_{ij}\); read off coefficients from the five pairs other than \(03\). This is a rational five-dimensional algorithm. For the total cut retain the possible constant polarization period as well (the full six-minor system avoids a separate normalization of that line).

## Asymmetric explicit initial data and exact replays

At \(d=(-1,0,2)\), parameter \(w=\sqrt h=3\) and differentiation with respect to \(w\), the result is
\[
G=\begin{pmatrix}
11/60&1/24&-11/12&-5/8\\
-1/12&11/60&1/12&0\\
0&-1/4&11/60&1/4\\
1/30&11/30&-4/15&-11/20
\end{pmatrix},
\quad W=\begin{pmatrix}-4&-23/2&91&125/2\\-1&0&-21&-14\end{pmatrix},
\quad \frac1{V_\Pi\gamma_1\gamma_2}=-\frac5{3888}.
\]
The four positive-sheet/absolute-\(Y\) real half-period rows at that point, as normalization targets, are approximately
\[
\begin{pmatrix}
1.56587411892315690120427&3.06510075459938019875747\\
-2.16528127777346484407049&-1.60958806609357002311811\\
3.17762853097341242456193&1.08890115772473625785524\\
-4.93364529628441244154816&-0.855260039104968124701686
\end{pmatrix}.
\]
The resulting \(C_9=0.0418121185061288213907546619\ldots\). Independent direct open-simplex cut integration agrees beyond \(10^{-31}\); this is an integration check on the normalization, not on the exact connection identities. The exact symbolic replay also checks flatness \(J'=GJ+JG^\mathsf T\), not merely each pole reduction separately.

```python
import sympy as s
x,w=s.symbols('x w')
d=(-1,0,2)
f=x*(x-1)*s.prod(x+(w-di)/(w+di) for di in d)
f0=s.Poly(f.subs(w,3),x).as_expr()
fd0=s.Poly(s.together(s.diff(f,w).subs(w,3)),x).as_expr()
inv=s.invert(s.diff(f0,x),f0,x)
B=s.zeros(4,4)
for j in range(4):
 R=-x**j*fd0/2
 U=s.rem(-2*R*inv,f0,x)
 V,r=s.div(R-s.diff(U,x)*f0+U*s.diff(f0,x)/2,f0,x)
 assert r==0 and s.degree(V,x)<=3
 assert s.cancel(R-(s.diff(U,x)*f0-U*s.diff(f0,x)/2+V*f0))==0
 for i in range(4):B[j,i]=s.Poly(V,x).nth(i)
print(f0,fd0)
print(B)
def cup(f0):
 c4=s.Poly(f0,x).nth(4); c3=s.Poly(f0,x).nth(3)
 J=s.zeros(4)
 for i,j,v in [(0,3,s.Rational(4,3)),(1,2,4),(1,3,-8*c4/3),(2,3,4*c3/3)]:J[i,j]=v;J[j,i]=-v
 return J
J=cup(f0);Jd=cup(fd0)-cup(0)
assert B*J+J*B.T==Jd
print('flat cup pairing verified',J)
u=[(s.Integer(3)-di)/(3+di) for di in d]
V0=s.prod(1+v for v in u); gam=[(3+d[i])*s.prod(1-u[i]/u[j] for j in range(3) if j!=i) for i in range(3)]
scale=1/(V0*gam[0]*gam[1])
K=(x+u[0])*(x+u[1])*(x-1)**2/(x*x)
W=s.zeros(2,4)
for j in range(2):
 R=s.cancel(x**j*K)
 for m in (2,1):
  exact=s.cancel(s.diff(f0,x)/(2*x**m)-m*f0/x**(m+1))
  fac=s.limit(x**m*R,x,0)/s.limit(x**m*exact,x,0)
  R=s.cancel(R-fac*exact)
 assert s.degree(R,x)<=3
 for i in range(4):W[j,i]=s.Poly(R,x).nth(i)
print('cut scale and differential rows',scale,W)
assert scale==-s.Rational(5,3888)

```

Half-period evaluation and reconstruction (uses the exact connection data above as the local reference):

```python
import mpmath as m
m.mp.dps=34
u=[m.mpf(2),m.mpf(1),m.mpf(1)/5]
L,M,H=sorted(-a for a in u)
def omega(j,a,b,c):
 def ff(q):
  x=a+(b-a)*m.sin(q)**2
  return 2*x**j/m.sqrt(abs(x*(x-1)*(x-c)))
 return m.quad(ff,[0,m.pi/2])
P=m.matrix([[omega(j,L,M,H),omega(j,M,H,L)] for j in range(4)])
W=m.matrix([[-4,-m.mpf(23)/2,91,m.mpf(125)/2],[-1,0,-21,-14]])
v=-(m.mpf(5)/3888)*m.det(W*P)
assert abs(v-m.mpf('0.0418121185061288213907546619'))<m.mpf('1e-27')
for row in P.tolist():print([m.nstr(z,24) for z in row])
print('cut',m.nstr(v,28))

```

Independent open-simplex/adjacent-root determinant comparison for three geometries:

```python
import mpmath as m
m.mp.dps=36
for d,w0 in [((-1,1,0),2),((-1,0,2),3),((-2,-1,1),4)]:
 w=m.mpf(w0); u=[(w-di)/(w+di) for di in d]; V=m.fprod(1+v for v in u)
 gam=[(w+d[i])*m.fprod(1-u[i]/u[j] for j in range(3) if j!=i) for i in range(3)]
 roots=sorted(-v for v in u)
 def R(x):
  return (x+u[0])*(x+u[1])*(x-1)**2/x**2
 def perf(j,L,H,other):
  def ff(t):
   x=L+(H-L)*m.sin(t)**2
   return 2*x**j*R(x)/m.sqrt(abs(x*(x-1)*(x-other)))
  return m.quad(ff,[0,m.pi/2])
 A=[perf(j,roots[0],roots[1],roots[2]) for j in (0,1)]
 B=[perf(j,roots[1],roots[2],roots[0]) for j in (0,1)]
 val=(A[0]*B[1]-A[1]*B[0])/(V*gam[0]*gam[1])
 def outer(Sr):
  r=1-Sr**2
  def ff(v):
   P=r*v;Q=r*(1-v);S=Sr**2
   X=d[0]*P+d[1]*Q+d[2]*S
   B=d[0]**2*P+d[1]**2*Q+d[2]**2*S
   return 2*r*r*m.sqrt(v*(1-v))*(w*w-B)**m.mpf('1.5')/(w*w-X*X)**m.mpf('2.5')
  return m.quad(ff,[0,m.mpf('.5'),1])
 target=m.quad(outer,[0,m.mpf('.5'),1])
 assert val>0 and abs(val-target)<m.mpf('1e-31')
 print(d,w0,m.nstr(val,28))

```

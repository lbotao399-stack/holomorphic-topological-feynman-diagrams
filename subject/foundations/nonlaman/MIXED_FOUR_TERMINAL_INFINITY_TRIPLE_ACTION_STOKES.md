# Three same-action physical infinity branches and triple exponential roots

This extends the earlier exact double-root result. The h=4 physical defect, the h=9 defect, and the once-looped lowest jump all have exp(R/2) at h=-R² but span three distinct power-leading modes R,1,R^-1 after constant combinations. Thus the local exponential characteristic polynomial has **triple** roots at ±1/4. This is genuine Stokes/differential enhancement within the same ordinary physical branch span, not a new ordinary loop direction.

## Actual large-negative continuation of the h=4 y-circle

Start with the exact h=4 defect circle in the endpoint chart y=v−3, r=(1−theta)/y. It encloses P=(h−4)/(1+(h−1)r/2) and Y_+=sqrt(h)−2, excluding Y_− and the r branch point 1/r. On the upper h half-plane Im(P)>0, since this real Möbius map has determinant 1+3r/2>0. Also Y_+ is above, Y_− below, and 1/r real. Thus their connecting slit can stay above the real y-axis along the same path used for the h→0 action and then along the upper side of the negative h ray. For real h=-R², the branch P can pass through y=infinity as r varies; this is just the projective continuation of that upper slit, not a contour forced through Y_− or 1/r. Indeed when P>0, P>2/r, while when P<0, |P|>=R². The y differential is regular at projective infinity even when P itself is there: its algebraic decay is O(y^-2) or better on these large legs, with no exponential singular there. One can continue with Im h>0 and take the limit using the uniform tail estimates below.

Choose a real diameter through the conjugate q pair from y=-2-3R to y=-2+3R, left to right, enclosing Y_+ above; return along the upper radius-3R arc. Detour above 1/r if on the diameter, to exclude that lower boundary point, and attach the P slit on its exterior side. For P positive the P legs lie in the right-hand cone and clear 1/r (indeed P>2/r); for P negative they stay at |y|>=3R or can be taken via projective infinity. Both choices are the continuous upper path, including P's passage through infinity. At the growing negative-real saddle the algebraic lifts are positive as transported from y=0, since P-polynomial, Q, and 1-r y are positive there and the fixed anchor y=0 does not cross their zeros on the connecting path. The diameter sign is therefore positive.

On the upper arc put w=(y+2)/R. The phase is -(1-r) R w/(1+w²)+O(1) uniformly; on |w|=3 its real part is ≤.3R+O(1). For positive legs/detours, Re(w/(1+w²))≥0 in the right half-plane; for large negative legs the same uniform gap follows from |w|≥3. Bounded y portions near the detour have bounded phase. Even as P becomes unbounded the legs have uniform integrable tail majorant polynomial(R)*(1+|y|)^-2: in the exact C density the factors at large y are R² y² sqrt(1-r y) sqrt(B) Q^-5/2, and sqrt(B)≤const R sqrt(1+|y|); Kprime is no worse. Thus no competing growing contribution from P, Y_theta, infinity, or r=1. This verifies the physical large-fibre contour without extrapolating an invalid fixed cap through projective infinity.

## Laplace jets and determinant

For the old a=1 once-infinity-loop saddle and the h9 saddle use the two contours and t=1/R expansions already staged in the [double-action note](MIXED_FOUR_TERMINAL_INFINITY_DOUBLE_ACTION_STOKES.md). For h4 set y=-R u and r=t tau. Its exact phase expands as
`kap=(u/t+u²−tau*u+t(−2u−tau*u²)+2t² tau*u)/(D−4tu+4t²)`, D=1+u².
The leading saddle is u=1 and tau has integrable weight tau^-1/2 exp(-tau/2); the phase offset at u=1 is (3-tau)/2. C scales as R^-1 exp(R/2) with nonzero positive constant, and the final rho scales as R exp(R/2). The saddle estimates are uniform on tau up to a small power of R, with polynomial tau remainders and Gaussian/Laplace domination. At larger tau the exact exp(-(const)*Rr) gap controls all factors; the theta endpoint weights do not contribute any unsuppressed term. A small complex R sector permits the same deformations, giving Cauchy differentiation of the normalized asymptotics.

Write C_i=phase*A_i R^-1 exp(R/2)(1+b_i/R+d_i/R²+O(R^-3)). Use the normalized exponent decomposition phi/t+psi+t chi+t² omega; phi=u/(1+u²). Write the nonexponential prefactor as leading g(u) times exp(t aa1+t² aa2+...). After multiplying e^psi, let L_j be the jth u derivative of log(g e^psi) at one, g_j the normalized derivatives therein. Then the Gaussian second and fourth correction functionals on a normalized amplitude are
`L_1(g)=9g_0/4+3g_1+g_2`,
`L_2(g)=345g_0/32+105g_1/4+75g_2/4+5g_3+g_4/2`.
They follow by expanding u=1+sqrt(t)*z and integrating moments of the variance-2 Gaussian (phi cubic, quartic, quintic, sextic Taylor coefficients are 1/4, -1/8, 0, 1/16). The code below computes the resulting rational b,d integrands exact-symbolically, retaining the source reciprocal 1/kap and the angular weights. For h4 the leading angular weight is proportional to tau^-1/2 exp(-tau/2) sqrt((1+tau)(1+tau/2)). For the other two use the weights in the double-action note.

In all three cases Kprime/C=−1/R+0/R²+O(R^-3) after saddle averaging. To verify the zero transport term explicitly: the local ratio's leading functions are -u (old) and -1/u (h9,h4). Its subleading mean is the order-t ratio at u=1 plus the derivative transport of this leading function. For the first two these cancel pointwise using psi'(1)=±(a−V)/2 and g'/g=-1. For h4 it reduces pointwise to 1−tau+tau/(1+tau)+tau/(2+tau); its weighted mean is zero by integrating the derivative of tau times the displayed leading angular weight. Thus
`rho_i=phase*(A_i/12) R exp(R/2)[1+(b_i−2)/R+(d_i−6b_i)/R²+O(R^-3)]`.
The constant coefficient determinant for normalized rows (1,b_i,d_i) is rigorously positive, enclosed [5.0030,5.3480] by the interval replay (and ≈5.17463). Consequently the transformed rows for rho are also independent. Constant combinations of actual physical branches cancel leading terms successively, yielding three genuine solutions with powers p=1,0,-1 multiplying exp(R/2).

## Triple root, same differential equation

The old and new defects solve the same monic algebraic annihilator by the coefficient-preserving loop powers and infinity coefficient invariance proved in the order-nine notes. Let x=-lambda/2 for lambda=1/2. At orders R^0,R^-1,R^-2 of the initial exponential equation after common factor scaling, the leading coefficient is P(x), then a polynomial of degree <=1 in p with top coefficient x P'(x)/lambda, then a polynomial of degree <=2 in p with top coefficient x² P''(x)/(2lambda²). To see this apply D_h=-(1/(2R))D_R repeatedly to exp(lambda R)R^p; at relative order k the leading p^k term is binomial(j,k)(p/lambda)^k for D_h^j. Laurent coefficient corrections are lower in p. Once the lower equations vanish identically in p, subleading terms of the scalar prefactor 1+c_1/R+c_2/R² contribute only those vanishing equations. The three actual values p=1,0,-1 thus force P,P',P'' to vanish at -1/4. Parity reflects the triple root to +1/4. This enhances the earlier double-root result; the indicial enhancement on the tame side is certified separately.

## Replays
First block produces b,d formulas from the phase and prefactor Taylor expansions; numerical means at the end are not used in the certificate. Second block uses interval integration to certify their determinant and also prints the separate odd-fractional mean ratio test. For the tau weight substitute tau=x²; on x≥12 the tail of all three h4 scalar integrands is <1e-20 using sqrt((1+x²)(1+x²/2))≤1+x², the displayed rational coefficient polynomials, and the standard tail bound ∫_A∞ x^k exp(-x²/2)dx≤2 A^(k-1) exp(-A²/2) for A²≥2(k-1). Finite intervals are enclosed by direct interval cell sums.

```python
import sympy as s
u,a,V,T,z=s.symbols('u a V T z',positive=True)
D=1+u*u;phi=u/D
def calc(which):
 if which==1:
  n=[u,a+u*u*V,a*u*V+a*a*u,a*a*u*u*V];dd=[D,2*a*u,a*a*u*u]
  aa1=-1/(2*u*T)+s.Rational(3,2)*u*V-5*a*u/D
  aa2=s.Rational(3,2)*a*a-1/(4*u*u*T*T)-s.Rational(3,4)*u*u*V*V-s.Rational(5,2)*(a*a*u*u/D-2*a*a*u*u/D**2)
 elif which==9:
  n=[u,a*u*u+V,a*a*u+a*u*V,a*a*V];dd=[D,2*a*u,a*a]
  aa1=s.Rational(3,2)*V/u-u/(2*T)-5*a*u/D
  aa2=s.Rational(3,2)*a*a+u*u/(4*T*T)-s.Rational(3,4)*V*V/(u*u)-s.Rational(5,2)*(a*a/D-2*a*a*u*u/D**2)
 else:
  n=[u,u*u-z*u,-2*u-z*u*u,2*z*u];dd=[D,-4*u,4]
  B=1+z*u/2;aa1=-s.Rational(3,2)*z-u/(2*B)+10*u/D
  aa2=1-s.Rational(3,4)*z*z+(4+z*u/2)/(2*B)-u*u/(4*B*B)-s.Rational(5,2)*(4/D-8*u*u/D**2)
 P=[phi]
 for k in [1,2,3]:P.append((n[k]-sum(dd[i]*P[k-i] for i in range(1,min(k,2)+1)))/D)
 psi,chi,om=P[1:]
 aa1-=psi/phi;aa2+=-chi/phi+psi*psi/(2*phi*phi)
 if which==4: lg=s.log(u)-s.Rational(3,2)*s.log(D)+s.log(1+z*u)/2+s.log(1+z*u/2)/2+psi
 else:lg=s.log(u)/2-s.Rational(3,2)*s.log(D)+psi
 L=[s.factor(s.diff(lg,u,j).subs(u,1)) for j in [1,2,3,4]]
 g=[1,L[0],L[1]+L[0]**2,L[2]+3*L[1]*L[0]+L[0]**3,L[3]+4*L[2]*L[0]+3*L[1]**2+6*L[1]*L[0]**2+L[0]**4]
 f=aa1+chi; v=[s.factor(s.diff(f,u,j).subs(u,1)) for j in [0,1,2]]
 L1=s.Rational(9,4)+3*g[1]+g[2]
 L2=s.Rational(345,32)+s.Rational(105,4)*g[1]+s.Rational(75,4)*g[2]+5*g[3]+g[4]/2
 b=s.factor(v[0]+L1)
 d=s.factor((aa2+om).subs(u,1)+v[0]**2/2+v[0]*L1+(3+2*g[1])*v[1]+v[2]+L2)
 return b,d
import numpy as np
from scipy.special import roots_jacobi,roots_genlaguerre
out=[]
for which in (1,9,4):
 b,d=calc(which);print('formula',which,b,d,flush=True)
 if which==4:
  zz,w=roots_genlaguerre(64,-.5);zz=2*zz
  W=w*np.sqrt((1+zz)*(1+zz/2))
  x=s.lambdify(z,b,'numpy')(zz);y=s.lambdify(z,d,'numpy')(zz)
 else:
  xx,w=roots_jacobi(64,-.5,.5) if which==1 else roots_jacobi(64,.5,.5)
  th=(xx+1)/2
  side,Tv,Vv=(1,(1+th)/2,4-th) if which==1 else (3,1-th/2,5-th)
  W=w*np.exp(Vv/2)*(Tv**.5 if which==1 else Tv**-.5)
  x=s.lambdify((a,T,V),b,'numpy')(side,Tv,Vv);y=s.lambdify((a,T,V),d,'numpy')(side,Tv,Vv)
 row=[1,np.sum(W*x)/sum(W),np.sum(W*y)/sum(W)]
 out.append(row);print('expect',which,row,flush=True)
print(np.linalg.det(out),flush=True)

```

```python
from mpmath import iv
iv.dps=30
def R(x):return iv.mpf(x)
def low(x):return float(x.a)
def hi(x):return float(x.b)
def many(f,b,n):
 A=None
 for j in range(n):
  x=iv.mpf([j,j+1])*b/n
  y=f(x)
  if A is None:A=[R(0) for _ in y]
  A=[u+v for u,v in zip(A,y)]
 return [x*b/n for x in A]
def line(a):
 def f(x):
  z=iv.sin(x)**2
  T=(1+z)/2 if a==1 else 1-z/2
  V=4-z if a==1 else 5-z
  w=(2*z*iv.sqrt(T) if a==1 else 2*z*(1-z)/iv.sqrt(T))*iv.exp(V/2)
  b=(T*V**2-2*T*V*a+2*T*V+2*T*a*a-6*T*a-T-2)/(4*T)
  d=(T*T*V**4-4*T*T*V**3*a+4*T*T*V**3+8*T*T*V**2*a*a-20*T*T*V**2*a-6*T*T*V**2-8*T*T*V*a**3+32*T*T*V*a*a+28*T*T*V*a+12*T*T*V+4*T*T*a**4-24*T*T*a**3+8*T*T*a*a-36*T*T*a-15*T*T-4*T*V*V+8*T*V*a+8*T*V-8*T*a*a+8*T*a-12*T+(-4 if a==1 else 12))/(32*T*T)
  w1=w*iv.exp(-V/2)*(1/T+3*a-V)
  rat=-(75*z**6-360*z**5+105*z**4+1240*z**3-471*z*z-1568*z-309)/(40*(z+1)**2*(z*z+1)) if a==1 else -(15*z**6-126*z**5+450*z**4-1032*z**3+1932*z*z-2760*z+1832)/(8*(z-2)**2*(z*z+2*z-10))
  return w,w*b,w*d,w1,w1*rat
 l=many(f,iv.pi/2,8192)
 return l[1]/l[0],l[2]/l[0],l[4]/l[3]
def f4(x):
 z=x*x
 w=2*iv.exp(-z/2)*iv.sqrt((1+z)*(1+z/2))
 b=-(6*z**5+17*z**4-14*z**3-80*z*z-76*z-20)/(4*(z+1)**2*(z+2)**2)
 d=(36*z**10+228*z**9+105*z**8-2844*z**7-10740*z**6-18600*z**5-17912*z**4-9648*z**3-2480*z*z-96*z+16)/(32*(z+1)**4*(z+2)**4)
 return w,w*b,w*d
L1=line(1); L9=line(3); l=many(f4,R(12),8192)
l=[x+R(['-1e-20','1e-20']) for x in l]
L4=l[1]/l[0],l[2]/l[0]
print('1',L1,'9',L9,'4',L4)
A=(L9[0]-L1[0])*(L4[1]-L1[1])-(L4[0]-L1[0])*(L9[1]-L1[1])
print('det',A)
assert A.a>0 and L1[2].a>L9[2].b

```

A cold replay regenerated both transport coefficients at all three actual contours and the outward determinant interval [5.0030734,5.3479038].

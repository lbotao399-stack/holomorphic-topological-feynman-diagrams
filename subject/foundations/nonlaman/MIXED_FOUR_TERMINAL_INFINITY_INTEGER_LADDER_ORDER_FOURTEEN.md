# Third inverse-h direction at infinity: physical scalar order lower bound fourteen

Use the pinned single-active-z physical amplitude. Let Delta be the direct lowest divided jump, S_top the full-simplex divided jump, and J9 the analytic Q-pair period on its real complementary contour, all already established as actual continued physical differences. This note proves the next independent direction **within their integer formal asymptotic ladders at infinity**. It does not seek a new ordinary contour class; their fractional ladders and infinity repeated-action branches are as in the [order-thirteen proof](MIXED_FOUR_TERMINAL_INFINITY_INTEGER_LADDER_ORDER_THIRTEEN.md). The exact interval sign certificate appears below. A nonzero determinant of the t²,t⁴,t⁶ integer coefficient rows forces an Euler root at h exponent −3, in addition to the seven earlier roots. Together with triple reflected exp(R/2) roots, this gives physical order ≥14. The known upper remains 18.

## Endpoint coefficient extraction and physical normalization

Put r=t² and let E_n=(4n²-8n+3)/3; it is the Euler multiplier on C at t^(2n). For each exact integral chart used below the matching argument already proved for the fractional ladders splits its asymptotics into fractional finite parts from the central t v scale, and integer finite parts from two endpoint scales. There are no matching logarithms, since the rational middle-tail exponents have odd half powers. Thus one can compute the integer coefficients through t^6 from independent endpoint finite parts. Cut differentiation commutes with their asymptotics by the same sector estimates, and the final multiplier of Kprime is +2/(3r). Per-row nonzero fixed normalization is harmless.

### Fixed v endpoints (Delta exterior and J9 complementary)

Put z=v-V, d=(v-a)^2, k=-z, k1=z v(v-a), k2=-d k1, k3=d² k1. Then kap=k+r k1+r²k2+r³k3+..., with a=1 for Delta exterior and a=3 for J9. C starts at r and Kprime starts at r. After factoring their respective signs and powers z^(3/2), z^(-1/2), their coefficient multipliers of G(kap),J(kap) are:
- Delta: `A_C=(1+a²r)(1+(a²+v/T)r)^(1/2)(1+dr)^(-5/2)`, `A_K=(1+(a²+v/T)r)^(1/2)(1+dr)^(-3/2)`; normalized rho integer endpoint contribution is the negative of the C-minus-K combination below, times sqrt(T).
- J9: `A_C=(1+a²r)^2(1+(a²-v/T)r)^(-1/2)(1+dr)^(-5/2)`, `A_K=(1+a²r)(1+(a²-v/T)r)^(-1/2)(1+dr)^(-3/2)`; normalized contribution is the C-minus-K combination times 1/sqrt(T).

The C-minus-K coefficient is the finite part of
`z^(-1/2) [ E_n z² [r^(n-1)] A_C G(kap) − [r^n] A_K J(kap)/3 ]`.
The missing r^0 term in rho from the Kprime plateau vanishes exactly (boundary primitive). At k=-z the source derivatives split into a pure rational monomial and exp(-z) Laurent-polynomial part; the monomial finite parts on the full half-line vanish, and each exp moment is Γ(j+1/2). Fixed lower-coordinate translation does not change the finite part, because all end powers are half-integral. The exact symbolic replay gives the specialized rational functions (times sqrt(pi)), referenced below.

### J9 scaled high endpoint

Put v=(1+a²r)x/r with 0<x<T, a=3. Let U=1+a²r, P1=U-Vr/x, Q1=(U-a r/x)^2+r/x², kap=(a x-1) U P1/(x Q1). C starts at r and Kprime at r², both with weight x^(-7/2)(T-x)^(-1/2), and multiplier respectively
`A_C=U^(5/2) P1^(3/2) Q1^(-5/2)`, `A_K=U^(3/2) P1^(-1/2) Q1^(-3/2)`.
The coefficient uses `[r^(n-1)] [E_n A_C G(kap)-A_K J(kap)/3]`. At n=1,2,3 the rational parts are respectively 0, 5(a x−1)/(3x), and −(a x−1)(7Vx+12a²x²−38ax+19)/(2x³). Thus all are Laurent monomials in x^j with j<=0; their beta finite parts vanish because B(j−5/2,1/2)=0. The apparent individual kap pole cancels exactly. Surviving exponentials are integrated by x=T/(1+z), giving z^(-1/2) exp(-z/T) times a polynomial, hence gamma moments. This supplies the exact high coefficients with the common exp(a−1/T)√pi factor.

### Delta scaled low endpoint: exact IBP removes all apparent source poles

Use U=r x, a=1, P0=1+Tx, Z=1-r x V, D=1+r(x²−2ax)+a²r²x², kap=(a−x−a² r x)Z/D. The fixed common weight is x sqrt(P0) dx; C starts at −r, Kprime at +r². Their multipliers are
`A_C=(1+a²r) sqrt(1+a²rxT/P0) Z^(3/2) D^(-5/2)`,
`A_K=sqrt(1+a²rxT/P0) Z^(-1/2) D^(-3/2)`.
Extract [r^(n-1)] of `−E_n A_C G(kap)+A_K J(kap)/3`. It initially contains derivatives G^(j)(a−x), J^(j)(a−x). Move every such derivative onto its coefficient (including x sqrt(P0)) by integration by parts in x, noting the sign from a−x cancels the ordinary IBP sign. At zero, the coefficient of a source derivative of order j vanishes to order >=j+1 because kap−(a−x)=O(r x) and the common weight has factor x. At infinity, every prospective IBP boundary term has half-integral asymptotic powers, hence zero finite part. This leaves sqrt(P0) times A(x)G(a−x)+B(x)J(a−x). Substituting J=2exp−G and G=(exp−1)/(a−x) gives rat=−(A−B)/(a−x), exp multiplier=2B−rat. Exact algebra cancels every a−x denominator for n=1,2,3; the sole denominator is a power of 1+Tx. This matters for certified integration: no removable source pole is evaluated naively.

With V=5−2T and a=1 the pure rational moments reduce to T^(-m-1) B(m+1,−p−m−1) for x^m(1+Tx)^p. The exp moments are I_(m,p)=∫_0∞ x^m (1+Tx)^p e^-x dx with p=1/2,−1/2,−3/2. The stable exact identities are
`F_-1/2=e^(1/T) sqrt(pi/T) erfc(1/sqrt(T))`,
`F_p=1+p T F_(p−1)`,
`I_(m+1,p)=(m+p+1−1/T) I_(m,p)+(m/T) I_(m−1,p)+δ_(m=0)/T`.
The code derives the polynomial coefficients by IBP and evaluates the three explicit angle integrals. At a T interval, enclose each positive I moment by the value at its appropriate endpoint (monotonicity in T follows from differentiation under the positive integral, with sign of p). This avoids unstable interval dependency in the moment recurrence. The erf alternating series on 1/sqrt(T)∈[1,sqrt2] gives the printed rigorous tail bound before the positive recurrences.

### Direct S_top expansion

The full-simplex leading C and Kprime at large h derive from powers (1−B/h)^(3/2)(1−M²/h)^(-5/2) and half-negative Kprime powers respectively, times G,J at kap=M(1−B/h)/(1−M²/h). Extract the usual Euler combination and substitute h=-t^-2. This gives three smooth two-dimensional simplex integrals. Stick-breaking P=p², Q=(1−P)z, z=sin²(theta), removes fractional endpoint weights; the interval cells are bounded without any cutoff or undetermined corner contribution (denominators here are powers of M≥1).

## Consequence of the exact determinant

The three independent integer jets, together with the existing fractional and exponential tests, give the new indicial root: choose constant coefficients canceling the t² and t⁴ integer terms across Delta,J9,S_top. The t^6 integer term survives because their 3×3 coefficient matrix is invertible. Their fractional terms can remain; the unramified scalar Laurent coefficients and D_h preserve parity-ladder classes, so only the integer lane forces the p=-3 root. The earlier seven roots and triple roots at ±1/4 then imply order at least 8+6=14. This is a scalar lower bound without degree cap, not a claim of a newly independent monodromy branch.

## Exact determinant sign without a two-dimensional quadrature

Write D,J for the three coefficient rows of Delta,J9. Their exact one-dimensional certified interval integrals yield cofactors c0=D1 J2-D2 J1, c1=D2 J0-D0 J2, c2=D0 J1-D1 J0 with c0>0, c1<0, c2>0 and c0-677c2>0. The index origin here is zero. The determinant is c0 S_1+c1 S_2+c2 S_3 for S_top coefficients at t²,t⁴,t⁶ respectively. The previous order13 proof gives S_1>0, S_2<0. Also S_3≥-677 S_1, pointwise before integration: put L=M² and V=B-M², so 1≤M≤3 and 0≤V≤1, and let C_3 and K'_4 denote the large-positive-h coefficients at h^-3,h^-4. The t^6 coefficient is -5 C_3+(2/3)K'_4. The C_3 formula is
`(L²-3LV+3V²/8)G+(-2MLV+3MV²/2)G'+LV² G''/2 ≤ (81+3/8+9/2)G`.
The Kprime coefficient is
`K'_4=(1/2)[(3L²+3LV/2+3V²/8)J+(-3MLV-MV²/2)J'+LV² J''/2]`.
Since J,J''≥0 and J'=3G'+2MG''≤9G, it is bounded below by −82.5*9*G/2. Combining gives -676.875 G. Finally S_1=(G+J)/3≥G since G'≥G/2 and M≥1. Hence the determinant is strictly positive without depending on a numerical S integral. The optional S integral in the code is only a cross-check and is not needed for the assertion.

## Exact interval replay

The code uses outward arbitrary precision interval cells for the angular integrals and alternating erf tail, with the stated exact special-function moment recurrence. The finite-part rational moments in Delta are already evaluated beta ratios and do not carry a sqrt(pi*T) factor; that factor belongs only to the fixed-v gamma moments.

```python
from mpmath import iv
from math import factorial
iv.dps=34
def R(x):return iv.mpf(x)
def hull(x,y):return R([x.a,y.b])
def epp(T,p):
 x=T**(-R(1)/2);u=1/T
 # erf(x), alternating and uniform x^2<=2.001 from domain.
 b=R(0)
 for j in range(36,-1,-1):b=b*u+R((-1)**j)/(factorial(j)*(2*j+1))
 erf=2*x*b/iv.sqrt(iv.pi)+R(['-1e-30','1e-30'])
 mid=iv.exp(u)*iv.sqrt(iv.pi/T)*(1-erf)
 return mid if p==-.5 else (2*(1-mid)/T if p==-1.5 else 1+T*mid/2)
def seq(T,p,N):
 g=[epp(T,p)]; g.append((p+1-1/T)*g[0]+1/T)
 for k in range(1,N):g.append((k+p+1-1/T)*g[k]+k*g[k-1]/T)
 return g
def allmom(T,p,N):
 l=seq(R(T.a),p,N);h=seq(R(T.b),p,N)
 return [hull(y,x) if p<0 else hull(x,y) for x,y in zip(l,h)]
def Dint(T):
 q=[(9*T+2)/(6*T),-(780*T**3-2325*T**2-311*T+22)/(24*T*T),(65520*T**5-474200*T**4+897009*T**3+68718*T*T-2909*T+246)/(64*T**3)]
 p=[0,-4*(7*T+4)/(63*T**3),8*(1155*T**3+803*T*T+484*T+304)/(3465*T**5)]
 C=[[0,R(2)/3],[0,(13-8*T)/3,-2*(5*T*T-T-15)/3,-(16*T*T-34*T-5)/3,2*T],[0,-4*(T-2)*(14*T-23),-(280*T**3-1138*T**2+1247*T-197)/2,-(980*T**4-5440*T**3+7691*T*T-352*T-2659)/12,(560*T**4-976*T**3-1891*T*T+2855*T+392)/6,(160*T**4-968*T**3+875*T*T+596*T+21)/4,-4*T*(24*T*T-62*T-9)/3,20*T*T/3]]
 out=[]
 for n in range(3):
  mm=allmom(T,.5-n,len(C[n])-1)
  out.append((iv.sqrt(iv.pi*T)*q[n]+p[n]+iv.e*sum(c*g for c,g in zip(C[n],mm)))/iv.sqrt(2))
 return out
def Jint(T):
 L=[-(21*T+2)/(6*T),-(780*T**3+929*T*T+81*T+14)/(8*T*T),-(199920*T**5+651000*T**4+699513*T**3+37354*T*T+3035*T+510)/(64*T**3)]
 Q=[-(3*T*T+4*T+4)/(6*T**(R(5)/2)),-(180*T**6+303*T**5+213*T**4+48*T**3+152*T*T-48*T+16)/(24*T**(R(11)/2)),-(25200*T**10+120600*T**9+212913*T**8+161712*T**7+69651*T**6+48108*T**5-13460*T**4+7520*T**3+208*T*T-320*T+64)/(192*T**(R(17)/2))]
 return [iv.sqrt(iv.pi)/2**(R(3)/2)*(l/iv.sqrt(T)+q*iv.exp(3-1/T)) for l,q in zip(L,Q)]
def dsum(n):
 D=[R(0)]*3; J=[R(0)]*3
 for i in range(n):
  x=iv.pi/2*R([i,i+1])/n; th=iv.sin(x)**2
  d=Dint((1+th)/2);j=Jint(1-th/2)
  D=[a+2*th*b for a,b in zip(D,d)]
  J=[a+2*th*(1-th)*b for a,b in zip(J,j)]
 return [[x*iv.pi/(2*n) for x in l] for l in [D,J]]
def sint(M,B):
 v=B-M*M;L=M*M;g=iv.expm1(M)/M;g1=(iv.exp(M)-g)/M;g2=(iv.exp(M)-2*g1)/M
 G=[g,g1,g2];J=[2*iv.exp(M)-z for z in G]
 k1=-M*v;k2=-M*v*L
 def pref(a,b,p,q):
  return [1,p*a+q*b,p*(p-1)*a*a/2+p*q*a*b+q*(q-1)*b*b/2]
 C=pref(-B,-L,R(3)/2,-R(5)/2);K=pref(-B,-L,-R(1)/2,-R(3)/2)
 def coeff(a,g,n):
  return [a[0]*g[0],a[1]*g[0]+a[0]*g[1]*k1,a[2]*g[0]+(a[1]*k1+a[0]*k2)*g[1]+a[0]*g[2]*k1*k1/2][n]
 return [(-1)**n*(R(4*n*n-8*n+3)/3*coeff(C,G,n-1)-coeff(K,J,n-1)/3) for n in [1,2,3]]
def ssum(n):
 out=[R(0)]*3
 for i in range(n):
  p=(R([i,i+1])/n)**2;w=2*p*(1-p)
  for j in range(n):
   th=iv.pi/2*R([j,j+1])/n;z=iv.sin(th)**2
   # stable forms preserving positivity
   M=p+(1-p)*(3-z);B=p+(1-p)*(9-5*z)
   vals=sint(M,B)
   out=[a+w*2*z*b for a,b in zip(out,vals)]
 return [x*iv.pi/(2*n*n) for x in out]
D,J=dsum(512)
print('DJ',D,J,flush=True)
c0=D[1]*J[2]-D[2]*J[1]
c1=D[2]*J[0]-D[0]*J[2]
c2=D[0]*J[1]-D[1]*J[0]
print('cofactors',c0,c1,c2,c0-677*c2,flush=True)
assert c0.a>0 and c1.b<0 and c2.a>0 and (c0-677*c2).a>0
```

Symbolic checkers for the displayed specialized coefficients (in order Delta low, J9 high, and fixed-v gamma ends):

```python
import sympy as s
x,a,V,T,r=s.symbols('x a V T r',positive=True);P=1+T*x;k=a-x
g=s.symbols('g0:4')
def sr(z):return s.series(z,r,0,3).removeO().expand()
Z=1-r*x*V;D=1+r*(x*x-2*a*x)+a*a*r*r*x*x
K=sr((a-x-a*a*r*x)*Z/D);dx=K-k
gc=sr(sum(g[j]*dx**j/s.factorial(j) for j in range(3)))
jj=s.symbols('j0:3'); jc=sr(sum(jj[j]*dx**j/s.factorial(j) for j in range(3)))
# Exact identities G'=(exp−G)/k, kG''=exp−2G', etc.
E=s.symbols('E')
vr={g[1]:(E-g[0])/k}
for j in (2,3):vr[g[j]]=s.factor((E-j*vr[g[j-1]])/k)
C=sr((1+a*a*r)*s.sqrt(1+a*a*r*x*T/P)*Z**s.Rational(3,2)*D**s.Rational(-5,2))*gc
Krow=sr(s.sqrt(1+a*a*r*x*T/P)*Z**s.Rational(-1,2)*D**s.Rational(-3,2))*jc
def der(f,n):
 for _ in range(n):f=s.cancel(s.diff(f,x)+f*T/(2*P))
 return f

JA={}
for n in [1,2,3]:
 p=s.Rational(4*n*n-8*n+3,3)
 c=s.Poly((C.expand().coeff(r,n-1)),*g);l=s.Poly((Krow.expand().coeff(r,n-1)),*jj)
 A=sum(der(-p*x*coef,sum(pows[j]*j for j in range(4))) for pows,coef in c.terms())
 B=sum(der(x*coef/3,sum(pows[j]*j for j in range(3))) for pows,coef in l.terms())
 rat=s.factor(-(A-B)/(a-x));ex=s.factor(2*B-rat)
 exponent=s.Rational(1,2)-(n-1)
 RP=s.Poly(s.cancel((rat*(1+T*x)**(n-1)).subs({a:1,V:5-2*T})),x)
 EP=s.Poly(s.cancel((ex*(1+T*x)**(n-1)).subs({a:1,V:5-2*T})),x)
 ratval=s.factor(sum(co*T**(-k-1)*s.gamma(k+1)*s.gamma(-exponent-k-1)/s.gamma(-exponent) for (k,),co in RP.terms()))
 JA[n]=(ratval,exponent,{k:s.factor(co) for (k,),co in EP.terms()})
 print(n,JA[n],flush=True)

```

```python
import sympy as s
a,V,T,x,z=s.symbols('a V T x z',positive=True)
p1=a*a-V/x;q1=2*a*a-2*a/x+1/x**2;q2=(a*a-a/x)**2
k=(a*x-1)/x;k1=k*(a*a+p1-q1);k2=k*(a*a*p1-q2+q1*q1-q1*(a*a+p1))
def pref(Q):
 A=[1,0,0]
 for b,p in Q:
  B=[s.binomial(p,j)*b**j for j in range(3)]
  A=[sum(A[i]*B[j-i] for i in range(j+1)) for j in range(3)]
 return A
C=pref([(a*a,s.Rational(5,2)),(p1,s.Rational(3,2)),(q1,s.Rational(-5,2))]);C[2]-=s.Rational(5,2)*q2
K=pref([(a*a,s.Rational(3,2)),(p1,s.Rational(-1,2)),(q1,s.Rational(-3,2))]);K[2]-=s.Rational(3,2)*q2
for n in (1,2,3):
 E=s.Rational(4*n*n-8*n+3,3)
 L=[E*C[j]+K[j]/3 for j in range(3)]
 W=[L[0]/k,L[1]/k-L[0]*k1/k**2,L[2]/k-L[1]*k1/k**2+L[0]*(k1*k1/k**3-k2/k**2)]
 print('rational',n,s.factor(-W[n-1]))
 B=[u-2*v/3 for u,v in zip(W,K)]
 ex=s.factor([B[0],B[1]+k1*B[0],B[2]+k1*B[1]+(k2+k1*k1/2)*B[0]][n-1])
 A=s.Poly(s.cancel((1+z)**2*ex.subs(x,T/(1+z))/T**3),z)
 out=sum(c*s.gamma(j+s.Rational(1,2))*T**(j+s.Rational(1,2)) for (j,),c in A.terms())
 print('ex',n,s.factor(out/s.sqrt(s.pi)),flush=True)

```

```python
import sympy as s
x,z,a,V,T=s.symbols('x z a V T',positive=True)
v=z+V;d=(v-a)**2;k1=z*v*(v-a);k2=-k1*d;k3=k1*d*d
def pref(Q):
 A=[s.Integer(1),0,0,0]
 for b,p in Q:
  B=[s.binomial(p,j)*b**j for j in range(4)]
  A=[sum(A[k]*B[j-k] for k in range(j+1)) for j in range(4)]
 return A
def gamma(P):
 out={}
 for w in s.Add.make_args(s.expand(P)):
  j=w.as_powers_dict().get(z,0)
  out[j]=out.get(j,0)+w/z**j
 return s.factor(sum(vv*s.gamma(j+s.Rational(1,2)) for j,vv in out.items())/s.sqrt(s.pi))
G=[-1/z,-1/z-1/z**2,-1/z-2/z**2-2/z**3]
J=[2+1/z,2+1/z+1/z**2,2+1/z+2/z**2+2/z**3,2+1/z+3/z**2+6/z**3+6/z**4]
for flag in [1,9]:
 if flag==9:
  C=pref([(a*a,2),(a*a-v/T,-s.Rational(1,2)),(d,-s.Rational(5,2))]);K=pref([(a*a,1),(a*a-v/T,-s.Rational(1,2)),(d,-s.Rational(3,2))]);sign=1
 else:
  C=pref([(a*a,1),(a*a+v/T,s.Rational(1,2)),(d,-s.Rational(5,2))]);K=pref([(a*a+v/T,s.Rational(1,2)),(d,-s.Rational(3,2))]);sign=-1
 for n in [1,2,3]:
  CV=[G[0], C[1]*G[0]+k1*G[1], C[2]*G[0]+(C[1]*k1+k2)*G[1]+k1*k1*G[2]/2][n-1]
  KV=[0,K[1]*J[0]+k1*J[1],K[2]*J[0]+(K[1]*k1+k2)*J[1]+k1*k1*J[2]/2,K[3]*J[0]+(K[2]*k1+K[1]*k2+k3)*J[1]+(K[1]*k1*k1/2+k1*k2)*J[2]+k1**3/6*J[3]][n]
  res=gamma(sign*(s.Rational(4*n*n-8*n+3,3)*z*z*CV-KV/3))
  print('LO',flag,n,s.factor(res.subs({a:1 if flag==1 else 3,V:(5-2*T) if flag==1 else (3+2*T)})),flush=True)

```

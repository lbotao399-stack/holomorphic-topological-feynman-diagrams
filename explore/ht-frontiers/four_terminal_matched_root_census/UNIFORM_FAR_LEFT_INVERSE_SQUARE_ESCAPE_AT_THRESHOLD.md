# Uniform far-left inverse-square root escape on the continuous bridge threshold line
Analytic theorem with exact signed coefficient algebra and previously verified true threshold. For every η∈[.204,.232], set d_c=δ_c(η) using the actual C_hat=0 curve. There are a common S_0<∞ and h>0 such that whenever |δ−δ_c(η)|<h, the phase interval ξ<−S_0 has exactly one simple real root if δ>δ_c, and none if δ≤δ_c. At δ↓δ_c from above its location is uniformly
ξ_far(δ,η) = −[−B1(δ_c,η)/A_δ(δ_c,η)]² (δ−δ_c)^(-2) [1+O(δ−δ_c)].
This is a local-in-parameter theorem about the far negative tail only. It is not a full real root census, a claim about a finite negative double fold, or a proof that the separate finite/deep double-fold branches connect. At exact δ=δ_c there is no finite far-tail zero. The simple root crosses downward as ξ increases in its far-left neighborhood.

## Exact first signed jet
Use pinned angular H and W(S)=S H(−S), S>0. First doing the s integral uses j! times U_j x^(-j−3/2) L(x), L=(1−qx)^(-3/2)(1−x)^(-1/2), times 1−exp(−Sx)E_j(Sx). The leading x^(-3/2) singular coefficients for U0/U1 are c,2c and U2/U3 lack that singularity; subtract these leading terms in the already-audited compensation, producing exact constant A and an exponentially small compensation part. Let h1=(1+3q)/2. In the first compensated half-integer coefficient, j=0 contribution is −([x]U0+h1 U0(0)), j=1 is (3/2)([x²]U1+h1[x]U1), j=2,3 vanish at the needed coefficients. Dividing by √π gives
B1=4 δ³ η (1+ηδ)^2(ηδ−2η−1)/√π <0.
This is exact for every physical δ,η in the strip, not only leading corner order. Earlier independently verified A=−(1−k)^2(1+z) I0 δ² C_hat, I0=(2/π)K(√q)>0. At δ=δ_c, A=0 and A_δ>0 by C_hat,δ<0. In particular the positive escape coefficient before squaring can also be written
16 δ_c η(1+2η−δ_c η) / [√π (2−δ_c) I0(δ_c,η)(−C_hat,δ(δ_c,η))].
This formula uses the actual elliptic threshold and slope, not a nominal exponential ratio.

## Uniform local proof
The known δ_c lies uniformly strictly between .0034 and .02 on compact η∈[.204,.232], and is analytic by exact C_hat,δ<0. Shrink h so the resulting parameter tube stays in δ>0 and q<1 with a uniform gap. The compensated W expansion is A+B1 S^(-1/2)+O(S^(-3/2)), uniformly together with a bounded log-S derivative which preserves the remainder order. For this bound use the Taylor remainder of U_j L on a fixed x≤1/2 chart after retaining the first remaining power; then integrate gamma moments of x^(1/2) times polynomials in Sx with exp(−Sx). On x≥1/2 and in the elementary compensation term there are uniform polynomial bounds times exp(−S/2), with the integrable endpoint weight. Any one fixed S∂_S derivative adds only finitely many powers of Sx. No claim of a convergent entire asymptotic jet expansion is needed.

Put u=S^(-1/2). W=A+B1 u+O(u³), with derivative in u equal to B1+O(u²), strictly negative for u in a common sufficiently small interval [0,u0]. Thus W decreases from A at u=0. At δ_c, W(u0)<0 uniformly by compactness and strict B1<0; shrink h to retain it. For δ>δ_c, A>0 and exactly one simple root occurs; A≤0 at/below δ_c rules out a positive u root in this interval. First expansion gives u=A/(-B1)+O(A³), and A=A_δ(δ_c)(δ−δ_c)+O((δ−δ_c)²) uniformly. Conversion ξ=−u^(-2) gives the claimed inverse-square law. ξ increases with u, and H=W/S has the same zeros/sign and inherits the downward crossing.

## Exact signed polynomial factor checker (source pinned)
```python
from pathlib import Path
from fractions import Fraction as F
import sympy as Y,json,sys,hashlib
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
d,e=Y.symbols('d e')
z=1-d;k=(1-e*d)/2;q=(2-d)*k
def ux(j,i):
 return sum(Y.Rational(n,b)*z**p*k**l for ((a,p,l),n,b) in U[j] if a==i)
h1=(1+3*q)/2
D1=Y.factor(-(ux(0,1)+h1*ux(0,0))+Y.Rational(3,2)*(ux(1,2)+h1*ux(1,1)))
assert ux(2,3)==0 and ux(3,4)==0
assert Y.Poly(D1-4*d**3*e*(1+d*e)**2*(d*e-2*e-1),d,e).is_zero
print('PASS exact signed first Watson jet factor')
```

## Quantitative exact coefficient bounds and orientation (author EXIT0)
Let C_esc=(−B1/A_δ)² at true δ_c(η). The exact verified hull over η∈[.204,.232] is [1.878459·10^-8, 4.45231906·10^-6], with C_esc strictly increasing in η. This is the coefficient of (δ−δ_c)^(-2), not an estimate of any finite fold's phase. Proof partitions η into 140 closed cells. For each intersection, actual δ_c is enclosed by monotone endpoint exact AGM bisection, not by a fitted asymptotic value. Use M=δ C_hat,δ<0 and differentiate along the threshold via δ_c′=δ_c C_hat,η/(−M), the exact elliptic m_q identity and I0_q/I0=(1−m)/(2(1−q)). For the unsquared positive coefficient, the logarithmic derivative is
2δ_c′/δ_c +1/η +(2−δ_c−ηδ_c′)/(1+2η−ηδ_c) +δ_c′/(2−δ_c) − (1−m) q′/[2(1−q)] − M′/M.
Directed replay proves a strictly positive lower bound in every cell (reported diagnostic min ~50.07), then uses exact endpoint coefficient bounds for the global hull. Scope unchanged: uniform far-left behavior near true δ_c, no claim of other root counts or branch ID.

The full exact code for this optional coefficient certificate follows (same source-independent threshold/AGM subroutines as earlier phase-strip note):
```python
from fractions import Fraction as F
from math import isqrt
B=2**220
def fx(a):
 a=F(a)*B;return a.__floor__(),a.__ceil__()
def fadd(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def fmul(x,y):
 z=[a*b for a in x for b in y];return min(z)//B,-(-max(z)//B)
def sq(x):
 assert x[0]>=0;return fmul(x,x)
def fsqrt(x):
 assert x[0]>=0;a=isqrt(x[0]*B);b=isqrt(x[1]*B);return a,b+(b*b!=x[1]*B)
def fdivide(x,q):
 a,b=F(x[0])/q,F(x[1])/q;return a.__floor__(),b.__ceil__()
def mean(q):
 a,b,T=fx(1),fsqrt(fx(1-q)),fx(q)
 for j in range(1,17):
  c=fdivide(sub(a,b),2)
  if c[1]<8: c=(0,max(c[1],0)); break
  c=(max(0,c[0]),max(0,c[1]))
  T=fadd(T,fmul(fx(2**j),sq(c)))
  a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 else:
  j+=1;c=fdivide(sub(a,b),2);c=(max(c[0],0),max(c[1],0))
 return fdivide((T[0],T[1]+fmul(fx(2**(j+1)),sq(c))[1]),2*q)
def residual(d,eta):
 q=(2-d)*(1-eta*d)/2
 A=-4*d*eta**2+6*d*eta-10*eta+1
 L=-6*d**3*eta**2+28*d**2*eta**2+5*d**2*eta-34*d*eta**2-19*d*eta+d+12*eta**2+14*eta-2
 return fadd(fx(A),fmul(fx(L),mean(q)))

from fractions import Fraction as F
from math import comb,isqrt
class I:
 def __init__(s,a,b=None):
  Q=2**260
  s.a,s.b=F((F(a)*Q).__floor__(),Q),F((F(a if b is None else b)*Q).__ceil__(),Q)
 def __add__(s,t):
  if not isinstance(t,I):t=I(t)
  return I(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return I(-s.b,-s.a)
 def __sub__(s,t):return s+-t
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,I):t=I(t)
  A=[s.a*t.a,s.a*t.b,s.b*t.a,s.b*t.b];return I(min(A),max(A))
 __rmul__=__mul__
 def __truediv__(s,t):
  if not isinstance(t,I):t=I(t)
  assert t.a>0
  return s*I(1/t.b,1/t.a)
 def __rtruediv__(s,t):return I(t)/s
 def __pow__(s,n):
  assert n>=0
  return I(1) if n==0 else s*s**(n-1)
 def sqrt(s):
  assert s.a>0
  S=10**80
  return I(F(isqrt((s.a*S*S).__floor__()),S),F(isqrt((s.b*S*S).__floor__())+1,S))
def artanh(q):
 assert 0<=q<F(1,10)
 N=11
 B=sum(q**(2*j+1)/F(2*j+1) for j in range(N))
 return I(B,B+q**(2*N+1)/(F(2*N+1)*(1-q*q)))
def log(Q):
 assert Q.a>=1 and Q.b<F(11,9)
 return 2*I(artanh((Q.a-1)/(Q.a+1)).a,artanh((Q.b-1)/(Q.b+1)).b)
def atan(q):
 B=sum((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(24))
 return I(B,B+q**49/49)
PI=16*atan(F(1,5))-4*atan(F(1,239));G=PI.sqrt()/2



import sympy as Y,json,sys,hashlib
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
from math import isqrt
HB=2**1800
def high(q):
 q=F(q)*HB
 return q.__floor__(),q.__ceil__()
def hscale(X,c):
 c=F(c)
 p,q=X if c>=0 else tuple(reversed(X))
 return (p*c).__floor__(),(q*c).__ceil__()
def hadd(X,Y):return X[0]+Y[0],X[1]+Y[1]
def hsub(X,Y):return X[0]-Y[1],X[1]-Y[0]
def hmul(X,Y):
 B=[x*y for x in X for y in Y]
 return min(B)//HB,-(-max(B)//HB)
def hsqrt(X):
 assert X[0]>=0
 a,b=isqrt(X[0]*HB),isqrt(X[1]*HB)
 return a,b+(b*b!=X[1]*HB)
def hrec(X):
 assert X[0]>0
 return HB*HB//X[1],-(-(HB*HB)//X[0])
def cut(X):return max(0,X[0]),max(0,X[1])
def agm_moment_base():
 a,b=high(1),hsqrt(high(1-q0));F0=high(q0)
 for j in range(1,19):
  c=cut(hscale(hsub(a,b),F(1,2)))
  F0=hadd(F0,hscale(hmul(c,c),2**j))
  a,b=hscale(hadd(a,b),F(1,2)),hsqrt(hmul(a,b))
 j=19
 c=cut(hscale(hsub(a,b),F(1,2)))
 F0=(F0[0],F0[1]+hscale(hmul(c,c),2**(j+1))[1])
 D=hrec((b[0],a[1]))
 V=hmul(D,hsub(high(1),hscale(F0,F(1,2))))
 return D,V

from functools import lru_cache

@lru_cache(None)
def MQ(q):
 global q0;q0=q
 N,V=agm_moment_base()
 D=I(F(N[0],HB),F(N[1],HB));E=I(F(V[0],HB),F(V[1],HB))
 return (1-E/D)/q
d,e,y=Y.symbols('d e y')
zz=Y.Poly(1-d,d,e);kk=Y.Poly((1-e*d)/2,d,e)
qq=Y.Poly((2-d)*(1-e*d)/2,d,e);gg=Y.Poly(1,d,e)-qq
UU={}
for ((i,j,k),n,b) in U[0]:
 UU[i]=UU.get(i,Y.Poly(0,d,e))+Y.Rational(n,b)*zz**j*kk**k
Mxp=max(UU)
# two polynomial coefficients of the positive factor 1-q times I_j.
P={-1:(Y.Poly(0,d,e),Y.Poly(1,d,e)),0:(gg,Y.Poly(0,d,e)),1:(Y.Poly(0,d,e),gg)}
for j in range(1,Mxp+1):
 P[j+1]=tuple((2*j*(2-qq)*P[j][i]-(2*j-1)*gg*P[j-1][i])/Y.Rational(2*j+1) for i in range(2))
A=B=Y.Poly(0,d,e)
for i,UU0 in UU.items():
 coeff=[sum((-1)**j*comb(i,j)*P[j-1][k] for j in range(i+1)) for k in range(2)]
 A+=UU0*qq**(Mxp-i)*coeff[0]
 B+=UU0*qq**(Mxp-i)*coeff[1]
lead=min(i for Q in [A,B] for (i,j),v in Q.terms())
print('common delta exponent',lead,'terms',len(A.terms()),len(B.terms()),flush=True)
AP=[(i-lead,j,F(c)) for (i,j),c in A.terms()]
BP=[(i-lead,j,F(c)) for (i,j),c in B.terms()]
def evalps(L,d,e):
 T={}
 for i,j,c in L:T[i]=T.get(i,F(0))+c*e**j
 a=I(0)
 for i in range(max(T),-1,-1):a=a*d+T.get(i,0)
 return a

AA=sum(Y.Rational(c.numerator,c.denominator)*d**i*e**j for i,j,c in AP)
BB=sum(Y.Rational(c.numerator,c.denominator)*d**i*e**j for i,j,c in BP)
At=-4*d*e**2+6*d*e-10*e+1
Bt=-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
G=Y.factor((AA+BB)*Bt+qq.as_expr()*BB*At)



facB=-(d-2)**5*(d*e-1)**3*(d*e+1)**2*(d*e-2*e-1)/384
Bpol=Y.cancel(BB/facB);Apol=Y.cancel(AA/(-facB*(d*e-2*e-1)))
N=(d*e-2*e-1)*Apol
der=Y.factor(Y.diff(N,d)*Bpol - N*Y.diff(Bpol,d))


Ylo=F('.204');Yhi=F('.232');Dhi=F('.020')
def envelope(P):
 lo=hi=F(0)
 for (i,j),cn in Y.Poly(P,d,e).terms():
  c=F(cn);a=(Ylo**j if i==0 else 0);b=Dhi**i*Yhi**j
  lo+=c*(a if c>0 else b)
  hi+=c*(b if c>0 else a)
 return lo,hi
assert Y.expand((Apol*(-facB*(d*e-2*e-1))-AA))==0
assert Y.expand(Bpol*facB-BB)==0
GP=(d-2)**5*(d*e-1)**4*(1+d*e)**2*(d*e-2*e-1)**2/768
PQ=Y.cancel(G/GP)
for label,obj in [('Bpol',Bpol),('threshold polynomial',PQ),('Rcrit d numerator',der),('C_hat B',Bt),('C_hat B_d',Y.diff(Bt,d)),('C_hat B_eta',Y.diff(Bt,e)),('C_hat A_eta',Y.diff(At,e))]:
 lb,ub=envelope(obj)
 print(label,float(lb),float(ub))

base0=-2*(2*e+1)*(6*e-1)**2
assert Y.expand(PQ.subs(d,0)-base0)==0
def bern(P):
 u,v=Y.symbols('u v')
 Rat=lambda z:Y.Rational(z.numerator,z.denominator)
 Q=Y.Poly(P.subs({d:Rat(Dhi)*u,e:Rat(Ylo)+Rat(Yhi-Ylo)*v}),u,v)
 w,z=Q.degree_list();coeff={(i,j):F(v0) for (i,j),v0 in Q.terms()}
 return [sum(a*F(comb(i,p),comb(w,p))*F(comb(j,q),comb(z,q)) for (p,q),a in coeff.items() if p<=i and q<=j) for i in range(w+1) for j in range(z+1)]
PQhi=max(bern(PQ))
print('PQ exact Bernstein upper',float(PQhi));assert PQhi<0
assert envelope(Bpol)[0]>0 and envelope(der)[1]<0
assert envelope(Bt)[0]>0 and envelope(Bt)[1]<2
assert envelope(Y.diff(Bt,d))[1]<-4 and envelope(Y.diff(At,d))[1]<F('1.4')
m985=MQ(F('.985'));print('m(.985)',float(m985.a))
assert m985.a>F(2,3)
Aeta=envelope(Y.diff(At,e))[0];Beta=envelope(Y.diff(Bt,e))[0]
# q is >.985, gamma>.5, -(m_q q_eta) <= (1/3)^2/(2*.985*.5).
assert (2-Dhi)*(1-Yhi*Dhi)/2>F('.985')
assert Aeta+F(2,3)*Beta-2*F(1,9)/F('.985')>0
D=F('.02');E=Yhi
q=(2-D)*(1-E*D)/2
a0=-4*D*E**2+6*D*E-10*E+1
b0=-6*D**3*E**2+28*D**2*E**2+5*D**2*E-34*D*E**2-19*D*E+D+12*E**2+14*E-2
upper=(a0+b0*MQ(q)).b
print('C_hat(.02,.232) upper',float(upper));assert upper<0
assert 12*Ylo**2+4*Ylo-1>0
print('PASS H(0)>0 uniformly for eta in [.204,.232] and d in [true d_c(eta),.02]')

# Optional two-sided quantitative phase-zero threshold on true threshold scale.
def cp(d,e):
 q=(2-d)*(1-e*d)/2
 A=-4*d*e**2+6*d*e-10*e+1
 B=-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
 return A+B*MQ(q)
@lru_cache(None)
def dc(e):
 l,r=F('.001'),F('.02')
 assert cp(l,e).a>0 and cp(r,e).b<0
 for i in range(54):
  c=(l+r)/2;R=cp(c,e)
  assert R.a>0 or R.b<0
  if R.a>0:l=c
  else:r=c
 return I(l,r)

def agmD(q):
 global q0
 q0=q;N,V=agm_moment_base()
 return I(F(N[0],HB),F(N[1],HB))
def info(d,e):
 q=(2-d)*(1-e*d)/2;p=d*(F(1,2)+e-e*d/2);g=p/d
 m=I(MQ(q.a).a,MQ(q.b).b)
 B=-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
 Ad=-4*e**2+6*e
 Ae=-8*d*e+6*d-10
 Bd=-18*d**2*e**2+56*d*e**2+10*d*e-34*e**2-19*e+1
 Be=-12*d**3*e+56*d**2*e+5*d**2-68*d*e-19*d+24*e+14
 qd=-(1+2*e)/2+e*d; qe=-(2-d)*d/2
 n=(1-m)**2-p*m**2
 mq=n/(2*q*p)
 CE=Ae+Be*m+B*mq*qe
 M=d*(Ad+Bd*m)+B*n*qd/(2*q*g)
 assert CE.a>0 and M.b<0
 dp=d*CE/(-M)
 qp=qd*dp+qe
 gp=1-(d+e*dp)/2
 Bp=Bd*dp+Be
 Bdp=(-36*d*e**2+56*e**2+10*e)*dp-36*d**2*e+112*d*e+10*d-68*e-19
 Ap=6-8*e
 qdp=-1+d+e*dp
 mp=mq*qp
 np=(-2*(1-m)-2*p*m)*mp+qp*m**2
 N0=B*n*qd/(2*q*g)
 MP=dp*(Ad+Bd*m)+d*(Ap+Bdp*m+Bd*mp)+(Bp*n*qd+B*np*qd+B*n*qdp)/(2*q*g)-N0*(qp/q+gp/g)
 logder=2*dp/d+1/e+(2-d-e*dp)/(1+2*e-d*e)+dp/(2-d)-(1-m)*qp/(2*p)+MP/(-M)
 DD=I(agmD(q.a).a,agmD(q.b).b)
 C=(16*d**2*e*(1+2*e-d*e)/(PI.sqrt()*(2-d)*DD*(-M)))**2
 return C,logder
out=[]
for j in range(140):
 a=F('.204')+j*F('.0002');b=a+F('.0002')
 E=I(a,b);D=I(dc(a).a,dc(b).b)
 R,L=info(D,E)
 assert L.a>0,(j,float(L.a),float(L.b))
 out.append((R,L))
print('min log derivative of positive unsquared escape coefficient',float(min(L.a for R,L in out)))
lo=info(dc(F('.204')),I('.204'))[0].a
hi=info(dc(F('.232')),I('.232'))[0].b
print('escape coefficient square exact endpoint hull in 1e−14',(lo*10**14).__floor__(),(hi*10**14).__ceil__())
print('PASS squared inverse-escape coefficient increases strictly on whole eta strip')
```

Both exact component checkers were independently cold-replayed against the pinned source and exited successfully.

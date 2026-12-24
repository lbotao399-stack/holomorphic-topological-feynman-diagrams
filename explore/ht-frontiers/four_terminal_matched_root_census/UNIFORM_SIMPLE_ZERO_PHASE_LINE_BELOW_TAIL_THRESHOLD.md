# Exact zero-phase crossing separates from the tail threshold on the bridge η strip
Independent cold replay passed the signed derivative and the 140-cell directed AGM ratio bounds. At each η∈[.204,.232], H(0) has precisely one sign-changing parameter zero δ_z=δ_z(η) in 0<δ≤.02, with exact
[
0.43 · δ_c(η)<δ_z(η)<0.80 · δ_c(η),
]
where δ_c is the **actual** negative-tail threshold, not nominal corner asymptotic. On the zero-phase curve H_ξ(0)>0, H_δ(0)>0. The local simple real root curve therefore goes from positive phase to negative phase as δ increases through δ_z. Just below δ_z (at each fixed η) it is an upward crossing at positive ξ; then the rigorously negative far-right tail forces at least one further sign-changing positive root. These are local/simple-root and lower-count statements. No exact whole-axis count, no simplicity of the second positive root, and **no** inference about the still separate negative multiple-root continuation.

## Proof
The earlier exact Legendre collapse gives sign(H(0))=sign(E(q)/K(q)−Rcrit(δ,η)), with B_*>0 after positive prefactors. As δ→0, E/K→0 while Rcrit tends to a positive number for η>1/6, using the explicit factored polynomials. The previous continuous strip proof gives strict increasing E/K−Rcrit and positivity at actual δ_c; hence a unique zero δ_z∈(0,δ_c), strict Hδ(0)>0 at it and local analytic threshold by IFT. The two-sided relative width replay checks E/K−Rcrit<0 on the entire actual .43 δ_c image and >0 on the actual .80 δ_c image across 140 closed rational η subintervals. It uses monotonic δ_c(η) from C_hat,η>0, C_hat,δ<0 and exact AGM endpoint bisections. For E/K in each interval use positivity of m+qm_q and exact q endpoint enclosures, rather than combining independently rounded point guesses.

For Hξ(0), the s integral gives exactly one half times the angular integral of x U0+U1. Collapse its moments through the same Legendre recurrence to two polynomial coefficients A1,B1 after multiplication by q^M(1−q)>0. At H(0)=0, I1/I0=−A_*/B_* and B_*>0; its sign is therefore that of A1 B_*−B1 A_*. Symbolic factorization leaves a positive prefactor for 0<δ≤.02 and a polynomial with strictly positive exact Bernstein lower bound; the recorded decimal form .423886848 is exact here, and code asserts the rational sign. Thus Hξ(0)>0 at δ_z. IFT gives local ξ'(δ)=−Hδ(0)/Hξ(0)<0. For δ just below the crossing, local positivity on the right of the simple positive root and negativity at ξ→+∞ imply a second, distinct positive sign-changing root, without assuming uniqueness or simplicity of the latter.

## Combined standalone exact replay
Pinned scaled_u.json; no arbitrary controls. The combined file contains both independently passed checks, with shared exact Legendre algebra. All mathematical decisions exact; approximate prints only diagnostics.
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

# H_xi(0): ds gives factor 1/2 and same angular weight.
V={}
for ((i,j,k),n,b) in U[0]:
 V[i+1]=V.get(i+1,Y.Poly(0,d,e))+Y.Rational(n,2*b)*zz**j*kk**k
for ((i,j,k),n,b) in U[1]:
 V[i]=V.get(i,Y.Poly(0,d,e))+Y.Rational(n,2*b)*zz**j*kk**k
Mv=max(V)
for j in range(max(P)+0,Mv+1):
 assert j in P and j-1 in P
 P[j+1]=tuple(Y.Rational(1,2*j+1)*(2*j*(2-qq)*P[j][i]-(2*j-1)*gg*P[j-1][i]) for i in range(2))
A1=B1=Y.Poly(0,d,e)
for i,V0 in V.items():
 coeff=[sum((-1)**j*comb(i,j)*P[j-1][k] for j in range(i+1)) for k in range(2)]
 A1+=V0*qq**(Mv-i)*coeff[0];B1+=V0*qq**(Mv-i)*coeff[1]
G1=Y.factor(A1.as_expr()*BB-B1.as_expr()*AA)
print('fixed phase crossing derivative sign factor',G1)

PREF=-d**3*(d-2)**10*(d*e-1)**8*(d*e+1)**4*(d*e-2*e-1)**3/983040
PC=Y.cancel(G1/PREF)
Lo=min(bern(PC))
print('exact Bern Hxi quotient lower',float(Lo));assert Lo>0
assert Y.expand(PC.subs(d,0)-6*(2*e+1)*(6*e-1)**2)==0
print('PASS H_xi(0)>0 at the unique true zero-phase threshold below d_c')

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
NN=[(i,j,F(c)) for (i,j),c in Y.Poly(N,d,e).terms()]
DD=[(i,j,F(c)) for (i,j),c in Y.Poly(Bpol,d,e).terms()]
def ev_interval(P,d,e):
 return sum(c*d**i*e**j for i,j,c in P)
def ratioG(E,D):
 q=(2-D)*(1-E*D)/2
 L=1-q.b*MQ(q.b);U=1-q.a*MQ(q.a)
 return I(L.a,U.b) - ev_interval(NN,D,E)/ev_interval(DD,D,E)
ans=[]
for j in range(140):
 a=F('.204')+j*F('.0002');b=a+F('.0002')
 E=I(a,b);D=I(dc(a).a,dc(b).b)
 S=ratioG(E,F('.43')*D)
 T=ratioG(E,F('.80')*D)
 ans.append((S,T))
 if S.b>=0 or T.a<=0:print('failed',j,float(S.b),float(T.a),flush=True)
print('max low',float(max(S.b for S,T in ans)),'min high',float(min(T.a for S,T in ans)))
assert all(S.b<0 and T.a>0 for S,T in ans)
print('PASS .43 delta_c < delta_z < .80 delta_c uniformly on the eta bridge strip')
```

## Physical orientation of the simple zero-phase line (separate author EXIT0)
The same exact polynomial ratio also proves the zero-phase line δ_z(η) is strictly increasing in η on the full η window, hence its physical t_z=(1−ηδ_z)/(1+ηδ_z) strictly decreases. At fixed δ, (E/K)_η=−q_η(m+q m_q), and q_η=−δ(2−δ)/2. Use m≤1, m≥2/3, 1−q=δγ and 2γ≥1 to bound (E/K)_η≤.02+1/9. The exact quotient derivative (Rcrit)_η has a Bernstein lower bound after division by a positive upper bound on Bpol², recorded diagnostic >1.2975 and exact test >.02+1/9. Thus (E/K−Rcrit)_η<0, while its δ derivative is strictly positive, yielding δ_z′>0 by IFT. This is not an orientation theorem about the unrelated negative double-root branch.

Append these lines to the derivative certificate (variables already defined) to reproduce:
```python
GM=Y.factor(Y.diff(N,e)*Bpol-N*Y.diff(Bpol,e))
lo=min(bern(GM));_,Bhi=envelope(Bpol)
print('Rcrit eta derivative lower',float(lo/Bhi**2))
assert lo>0 and lo/Bhi**2>F('.02')+F(1,9)
print('PASS Rcrit_eta exceeds E/K eta derivative uniformly; d_z(eta) strictly increases and t_z(eta) strictly decreases')
```

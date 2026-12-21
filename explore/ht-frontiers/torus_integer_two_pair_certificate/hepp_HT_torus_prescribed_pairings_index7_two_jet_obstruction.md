# Original covector pairings: a non-unimodular index-seven obstruction to the two-jet proof

There are two distinct notions of preserving the covector. If \(a,b\) are primitive integer sources and \(d\) is an **integral** covector with \(d\cdot a=0,d\cdot b=-1\), then \((a,b)\) is necessarily unimodular: \(d\) is a surjective integer linear form, a generates its primitive kernel, and b is a lift of −1. Equivalently for \(D=\det(a,b)\) the unique covector with these pairings is \(d=-Ja/D\), \(J(x,y)=(-y,x)\), and primitivity of a means its exact denominator is \(|D|\). In particular a literal fixed integral covector such as (1,−1) does not admit a non-unimodular counterexample. If one only preserves the pairings, rational d is allowed and the following exact discriminating fixture applies.

## Geometric and phase fixture

Take
\[
a=(2,1),\quad b=(1,4),\quad d=(1/7,-2/7),\qquad \det(a,b)=7.
\]
Let r be the unique root in the rational interval \((-366/1000,-365/1000)\) of \(R(r)=5153r^3-4085r^2-568r+588\). Put
\[
v=\frac{30-171r}{3(r-1)(5r+3)(r-2)},\quad B=\sqrt v,\quad A=rB,\quad
t=(2B-A)/7,\qquad
L=\begin{pmatrix}1&0\\(A-t)/2&t\end{pmatrix},\quad Q=L^{\mathsf T}L .
\]
The interval checks give \(8<v<33/4\) and \(0<t<1\). In the normalized horizontal reciprocal frame the labels are (2,1) and the transverse coordinates are A,B: \(La=(2,A)\), \(Lb=(1,B)\). The horizontal pair \(k=(1,0)\) is uniquely shortest with λ=1, since for an integer mode (x,y) its dual vector has second component y/t and every y≠0 has length >1. The squared transverse source determinant \((2B-A)^2>44\) is explicitly outside the formerly crucial unimodular bound 4/3; also the source norms are unequal (the a norm is <6 and the b norm >9), so this is not a reflection-odd construction.

At \((n,j)=(2,1)\) the S₂ zero cubic after putting A=rB is precisely \(C(r)v+L_0(r)=0\) where \(C=3(r-1)(5r+3)(r-2)\), \(L_0=171r-30\). On that locus the exact S₃ numerator factors through the cubic R, with no determinant or exceptional factor zero in the isolating interval; hence S₂=S₃=0 exactly. No leading lower-power term exists since the labels are fully distinct.

## Fourth jet and sign

The full next jet has the form \(S_4=C_0(r)+K^2C_2(r)\), \(K=2\pi\), with
\[
C_2=
-\frac{8(9613r^6+44537r^5-234732r^4+109324r^3+62576r^2-19152r-4032)}
{81(r-2)^3(r-1)(5r+3)^2},
\]
\[
C_0=
-\frac{3869605r^5-7596720r^4+3891669r^3+357826r^2-590532r+82488}
 {9(r-2)^3(5r+3)^2}.
\]
The top term follows from the independently proved rational top-phase Watson generator. The constant term is computed by the direct weighted cubic residue and simple-circle-sector correction, using 0-degree exact Laurent simplex integration below. As a check the top numerator is coprime to R. Simple rational Horner interval evaluation over the displayed isolating interval and \(39<K^2<40\) gives
\[
-287<S_4<-252<0.
\]
All numerical endpoints here are exact rationals; they are not a numerical Borel subtraction. Since the next reciprocal length has a strict gap, the full actual-minus-prescribed-real-Laplace contrast is
\[
C(\rho;Q)\sim \frac{S_4}{16\pi}\rho^{9/2}e^{-2\pi/\rho}<0 .
\]
Thus the original geometry proof and its two-jet exclusion **do not transfer** to a non-unimodular pair even with preserved covector pairings, if covector integrality is dropped. This fixture does retain the original geometric action at a fourth jet; it neither proves nor disproves a universal no-gap theorem for all rational prescribed-pairing sources.

## Exact root and geometry certificate

```python
from fractions import Fraction as F
a,b=F(-366,1000),F(-365,1000)
def R(r):return 5153*r**3-4085*r**2-568*r+588
assert R(a)<0<R(b)
assert 15459*b*b-8170*b-568>0
vmin=(30-171*b)/(3*(1-a)*(2-a)*(3+5*b))
vmax=(30-171*a)/(3*(1-b)*(2-b)*(3+5*a))
assert 8<vmin<vmax<F(33,4)
assert (2-b)**2*8>44 and (2-a)**2*F(33,4)<49
print('isolated cubic root and unique shortest geometry verified')

```

## Exact S3 factor and top S4 replay

```python

import sympy as s
A,B,dx,dy,m=s.symbols('A B dx dy m')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(P,A,B,dx,dy,m).terms()
n,j,r,v=s.symbols('n j r v')
C=3*(r-1)*(5*r+3)*(j*r-n)
L=(19*j**3-10*j**2*n-61*j*n**2+52*n**3)*r+33*j*j*n-42*j*n*n+9*n**3
R=s.expand(sum(c*r**i*(r if x else -n)*v**((i+k-y)//2)*(n-j)**e*j**(5-i-k-e) for (i,k,x,y,e),c in terms))
subs=s.factor(s.cancel(C*C*R.subs(v,-L/C)))
print('after S2',subs,flush=True)
H=s.cancel(subs/(-288*(j-n)**3*(r-1)**2*(5*r+3)*(j*r-n)))
print('H',s.factor(H),flush=True)
assert s.factor(H.subs({n:2,j:1})+5153*r**3-4085*r**2-568*r+588)==0

import sympy as s
r,v,z=s.symbols('r v z',real=True)
R=5153*r**3-4085*r**2-568*r+588
n=2;j=1
dx=r/(2-r)
P={1:4+r*r*v,2:1+v}
def src(a):
 sign=1 if a>0 else -1
 return sign*(2 if abs(a)==1 else 1), sign*(0 if abs(a)==1 else -1)
def dot(a,b):
 return (1 if a*b>0 else -1)*(P[abs(a)] if abs(a)==abs(b) else 2+r*v)
def conv(a,b,k):
 out=[0]*(k+1)
 for i,c in enumerate(a):
  for q,d in enumerate(b[:k+1-i]):out[i+q]+=c*d
 return [s.expand(o) for o in out]
def inv(poly,k):
 out=[s.S.One/poly[0]]
 for k0 in range(1,k+1):
  out.append(s.expand(-sum(poly[i]*out[k0-i] for i in range(1,min(k0+1,len(poly))))/poly[0]))
 return out
def finish(k):
 total=0
 for group,I in [([1,2,-2],2),([2,1,-1],1)]:
  for a in group:
   a0,ad=src(a);i0,_=src(I);Ma=P[abs(a)]
   H=conv(conv([2*t for t in conv([dx,-ad],[i0,-dot(a,I)],k)],inv([-1,2*a0,-Ma],k),k),inv([3,2*a0,-Ma],k),k)
   for b in group:
    if a!=b:
     b0,_=src(b)
     H=conv(H,inv([a0-b0,-(Ma+P[abs(b)]-2*dot(a,b))/2],k),k)
   total+=-2*(-1)**(k//2)*H[k]
 aa=inv([9,0,-6*P[1]-4*n*n,0,P[1]**2],k-2)
 bb=inv([9,0,-6*P[2]-4*j*j,0,P[2]**2],k-2)
 total+=8*dx*(-1)**((k-2)//2)*conv(conv([3*(n+j),0,-(P[1]*j+P[2]*n)],aa,k-2),bb,k-2)[k-2]
 return s.factor(total)
C=3*(r-1)*(5*r+3)*(r-2);L=(19-20-244+416)*r+66-168+72
print('C L',C,L)
X=s.factor(finish(4));print('topS4',X)
Y=s.factor(X.subs(v,-L/C)); print('on C2',Y)
U,V=s.fraction(Y); g=s.gcd(U,R);print('gcd',g,'remnum',s.rem(U,R,r))
assert s.degree(g,r)==0

```

## Exact constant S4 replay

```python

import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I
from math import factorial as fact,comb
from functools import lru_cache
from collections import defaultdict
RG,X,Y,W,K=ring('X,Y,W,K',QQ_I)
F=QQ_I
I=F.imag_unit
N=10
RS,p,S,Z,t1,t2,t3=ring('p,S,Z,t1,t2,t3',QQ_I)
RP,pp,ss,zz=ring('p,S,Z',QQ_I)
D=11
factors=[pp,pp-1,pp+1]
L=(pp*(pp-1)*(pp+1))**D
def con(v):return {(0,0):RG(v)} if v else {}
def add(*args):
 z={}
 for a in args:
  for k,v in a.items():z[k]=z.get(k,RG.zero)+v
 return {k:v for k,v in z.items() if v}
def mul(a,b):
 z={}
 for (j,k),v in a.items():
  for (l,m),w in b.items():
   if j+l<=N:z[j+l,k+m]=z.get((j+l,k+m),RG.zero)+v*w
 return {k:v for k,v in z.items() if v}
def scale(a,b):return {k:v*b for k,v in a.items() if v*b}
def sh(a,shift):return {(p+shift,q):v for (p,q),v in a.items() if 0<=p+shift<=N}
def powers(a,maxn):
 arr=[con(1)]
 for j in range(maxn):arr.append(mul(arr[-1],a))
 return arr
T={(2,2):RG.one,(4,0):K*K*W}
N=12
Apow=powers(T,6)
a_minus=add(*(scale(Apow[k],F.convert(s.binomial(s.Rational(1,2),k))) for k in range(1,7)))
phase=sh(scale(add(a_minus,{(2,2):RG(-F.convert(s.Rational(1,2)))}),-1),-2)
N=10
exp=add(*(scale(a,F.convert(s.Rational(1,fact(k)))) for k,a in enumerate(powers(phase,5))))
def inva(l):return add(*(scale(Apow[k],F.convert(s.binomial(-s.Rational(l,2),k))) for k in range(6)))
dxshift=add(scale({k:v for k,v in a_minus.items() if k[0]<=N},-I),{(2,0):-K*X})
dyshift={(1,1):RG.one,(2,0):-K*Y}
xp=powers(dxshift,5);yp=powers(dyshift,10)
RX,dx,dy=ring('dx,dy',QQ_I)
dq=-2*I*dx+dx*dx+dy*dy
def trunc(p,k):return RX.from_dict({(a,b):v for (a,b),v in p.items() if 2*a+b<=k})
def approx_inv(const,k):
 out=RX.one/F(const); t=out
 for r in range(1,k//2+1):
  t=trunc(-t*dq/F(const),k);out+=t
 return out
# Extra dx degree needed for derivative terms (d/dx has weight 2).
invQ=approx_inv(-1,14)*approx_inv(3,14)
def genH(sig):
 a,b=sig
 uv=[-I+dx,dy]
 base=trunc(-2*uv[a]*uv[b]*invQ,14)
 def evalpoly(poly,lim):
  return add(*(scale(mul(xp[a],yp[b]),v) for (a,b),v in poly.items() if 2*a+b<=lim))
 H0=evalpoly(base,10);Hx=evalpoly(base.diff(dx),8);Hxx=evalpoly(base.diff(dx).diff(dx),6)
 z=add(mul(inva(3),H0),sh(scale(mul(inva(3),Hx),2*I),2),sh(scale(mul(inva(4),H0),3),2),
  sh(scale(mul(inva(3),Hxx),-1),4),sh(scale(mul(inva(4),Hx),3*I),4),sh(scale(mul(inva(5),H0),3),4))
 f=mul(exp,z)
 def out(j):
  p=RG.zero
  for (k,l),v in f.items():
   if k==2*j and l%2==0:p+=v*int(s.factorial2(l-1) if l else 1)
  return p
 return [out(j) for j in [4]]
gm=[genH(s) for s in [(0,0),(0,1),(1,1)]]
print('done generic integrands',[[len(z) for z in row] for row in gm],flush=True)
def identify(d):
 for j,x in enumerate(factors):
  if d==x:return j,1
  if d==-x:return j,-1
 if d==RP.one:return 3,1
 if d==-RP.one:return 3,-1
 raise ValueError(d)
@lru_cache(None)
def quotient(i,j,r,t):
 ex=[D]*3
 if i<3:ex[i]-=r
 if j<3:ex[j]-=t
 return factors[0]**ex[0]*factors[1]**ex[1]*factors[2]**ex[2]
@lru_cache(None)
def numerator_moment(deg, order, labels):
 out=RP.zero
 for j in range(3):
  k=order-(sum(deg)-deg[j])
  if k<0 or k>deg[j]:continue
  a,b=[u for u in range(3) if u!=j]
  si,sl=labels[j]-labels[a],labels[j]-labels[b]
  for h in range(k+1):
   d1=deg[a]+h;d2=deg[b]+k-h
   c=2*comb(deg[j],k)*(-1)**k*comb(k,h)*fact(d1)*fact(d2)/ (si**(d1+1)*sl**(d2+1))
   out+=RP(F(c))
 return out
@lru_cache(None)
def mkey(deg,order,labels):
 return numerator_moment(deg,order,labels)
def subterm(coeffs,cx,cy,V,d,Ix):
 xp=[cx**k for k in range(6)];yp=[cy**k for k in range(6)];vp=[V**k for k in range(6)]
 out={}
 for f,g in zip(coeffs,[d[0]*Ix[0],d[0]*Ix[1]+d[1]*Ix[0],d[1]*Ix[1]]):
  for (x,y,w,k),v in f.items():
   out[k]=out.get(k,RS.zero)+v*xp[x]*yp[y]*vp[w]*g
 return out
def moment(bypower,labels,jout):
 out=RP.zero
 for k,P in bypower.items():
  order=k-jout-2
  if order<0:continue
  phase=I**(-(order+2))
  sub={}
  for (a,b,c,x,y,z),v in P.items():
   w=(phase*v).x
   if not w:continue
   key=(x,y,z)
   reduced=(a,max(b-c,0),max(c-b,0))
   sub.setdefault(key,{})[reduced]=sub.setdefault(key,{}).get(reduced,F.zero)+F(w)
  for deg,cd in sub.items():
   mon=RP.from_dict(cd)
   if mon:out+=mon*mkey(deg,order,labels)
 return out
nP=s.Integer(2);jP=s.Integer(1)
a=(RS(2),p*S);b=(RS(1),S);d=(p,-2*Z)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def neg(a):return tuple(-z for z in a)
res={}
for group,Ix,labels in [([a,b,neg(b)],b,(nP,jP,-jP)),([b,a,neg(a)],a,(jP,nP,-nP))]:
 ts=[t1,t2,t3];cx=sum(t*c[0] for t,c in zip(ts,group));cy=sum(t*c[1] for t,c in zip(ts,group))
 V=sum(t*dot(c,c) for t,c in zip(ts,group))-cx*cx-cy*cy
 for jj in range(1):
  by=subterm([row[jj] for row in gm],cx,cy,V,d,Ix)
  for n in [0]:
   z=moment(by,labels,n)
   res[jj+4,n]=res.get((jj+4,n),RP.zero)+z
  print('finished group',labels,jj+4,flush=True)
# Save symbolic fractions for both groups, not m2 yet.
names=s.symbols('p S Z')


r,B,Z0=names
R=5153*r**3-4085*r**2-568*r+588
vv=(30-171*r)/(3*(r-1)*(5*r+3)*(r-2))
m1=s.factor(res[4,0].as_expr(*names).subs(Z0,1/B)/(2-r))
D=r/(2-r);ES=-2*(r+1)/(2-r)
m2=s.factor(s.Rational(8,27)*(s.Rational(9,128)*3*D+s.Rational(3,8)*(3*D-ES)))
G=s.factor(m1+m2)
print('S4 K0',G,flush=True)
Y=s.factor(G.subs(B*B,vv))
print('on S2',Y,flush=True)
assert s.cancel(Y+(3869605*r**5-7596720*r**4+3891669*r**3+357826*r**2-590532*r+82488)/(9*(r-2)**3*(5*r+3)**2))==0

```

## Exact phase/sign interval replay

```python

from fractions import Fraction as Q
I=(Q(-366,1000),Q(-365,1000))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):v=[x*y for x in a for y in b];return min(v),max(v)
def div(a,b):assert not b[0]<=0<=b[1];return mul(a,(1/b[1],1/b[0]))
def scale(a,x):return mul(a,(Q(x),Q(x)))
def poly(coeff): 
 v=(Q(0),Q(0))
 for c in coeff:v=add(mul(v,I),(Q(c),Q(c)))
 return v
rr1=poly([9613,44537,-234732,109324,62576,-19152,-4032]);rr0=poly([3869605,-7596720,3891669,357826,-590532,82488])
x2=poly([1,-2]);x3=mul(mul(x2,x2),x2)
s2=mul(poly([5,3]),poly([5,3]))
den1=scale(mul(mul(x3,poly([1,-1])),s2),81)
den0=scale(mul(x3,s2),9)
L1=div(scale(rr1,-8),den1);L0=div(neg(rr0),den0)
V=add(L0,mul(L1,(Q(39),Q(40))))
print('top',tuple(float(a) for a in L1),'constant',tuple(float(a) for a in L0),'sum',tuple(float(a) for a in V),'uniform',V[0]>-8000,V[1]<8000)
assert -287<V[0]<=V[1]<-252

```

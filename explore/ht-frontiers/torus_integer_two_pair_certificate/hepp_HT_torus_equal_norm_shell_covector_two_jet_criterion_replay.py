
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
 return [out(j) for j in [2,3]]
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
  i,si=identify(labels[j]-labels[a]);l,sl=identify(labels[j]-labels[b])
  for h in range(k+1):
   d1=deg[a]+h;d2=deg[b]+k-h
   c=2*comb(deg[j],k)*(-1)**k*comb(k,h)*fact(d1)*fact(d2)*si**(d1+1)*sl**(d2+1)
   out+=c*quotient(i,l,d1+1,d2+1)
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
n=(p+1)/2;j=(p-1)/2
nP=(pp+1)/2;jP=(pp-1)/2
a=(n,(S-p*Z)/2);b=(j,(S+p*Z)/2);d=(p,S)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def neg(a):return tuple(-z for z in a)
res={}
for group,Ix,labels in [([a,b,neg(b)],b,(nP,jP,-jP)),([b,a,neg(a)],a,(jP,nP,-nP))]:
 ts=[t1,t2,t3];cx=sum(t*c[0] for t,c in zip(ts,group));cy=sum(t*c[1] for t,c in zip(ts,group))
 V=sum(t*dot(c,c) for t,c in zip(ts,group))-cx*cx-cy*cy
 for jj in range(2):
  by=subterm([row[jj] for row in gm],cx,cy,V,d,Ix)
  for n in [0]:
   z=moment(by,labels,n)
   res[jj+2,n]=res.get((jj+2,n),RP.zero)+z
  print('finished group',labels,jj+2,flush=True)
# Save symbolic fractions for both groups, not m2 yet.
names=s.symbols('p S Z')


p0,S0=names[:2]
m2={2:8*p0*p0/27,3:(7*p0*p0-8*S0*S0)/27}
vals={}
for (jj,k),raw in res.items():
 E=s.cancel(raw.as_expr(*names).subs(names[2],1/S0)/L.as_expr(*names))
 T=s.factor(E+m2[jj])
 print('EVEN FULL',jj,T,flush=True)
 vals[jj]=T
assert s.cancel(vals[2]-2*(21*S0*S0-34*p0*p0-3*p0**4/S0**2)/27)==0
assert s.cancel(vals[3]-(419*S0**6-262*S0**4*p0**2+171*S0**2*p0**4+72*p0**6)/(108*S0**4))==0
assert s.cancel(vals[3]-s.Rational(15,8)*vals[2]-2*(S0*S0+p0*p0)*(13*S0**4+18*S0*S0*p0*p0+9*p0**4)/(27*S0**4))==0
P=s.Rational(140,3)
Es=s.factor(sum(s.Rational(2,27)*(21*(P-u*u)-34*u*u-3*u**4/(P-u*u)) for u in [2,6]))
Rs=s.factor(sum(s.Rational(2,27)*P*(13+18*u*u/(P-u*u)+9*u**4/(P-u*u)**2) for u in [2,6]))
Os=s.Rational(416,27)
assert Es==-s.Rational(1615,36) and Rs==s.Rational(6846595,10368)
assert -Es/Os==s.Rational(4845,1664)
print('complete equal-norm covector two-jet rank and fixture coefficients verified')


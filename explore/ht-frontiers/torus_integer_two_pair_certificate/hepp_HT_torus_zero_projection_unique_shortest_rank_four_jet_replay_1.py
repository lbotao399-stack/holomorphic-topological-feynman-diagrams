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

@lru_cache(None)
def repeat_moment(deg,order,labels):
 ix=next(i for i in range(3) if labels.count(labels[i])==1)
 rem=[r for r in range(3) if r!=ix]; a,b=[deg[r] for r in rem]
 c=deg[ix]; L=a+b+1; delta=labels[ix]-labels[rem[0]]
 if order>c+L:return RP.zero
 end1=comb(c,order-L)*(-1)**L if L<=order<=c+L else 0
 end0=comb(L,order-c)*(-1)**(order-c) if c<=order<=c+L else 0
 beta=F.convert(s.Rational(2*fact(a)*fact(b),fact(a+b+1)))
 return RP(beta*(-1)**order*fact(order)*(end1-end0)/delta**(order+1))
def M(bypower,labels,jout):
 if len(set(labels))==3:return moment(bypower,labels,jout)
 out=RP.zero
 for k,P in bypower.items():
  order=k-jout-1
  if order<0:continue
  phase=I**(-(order+1));sub={}
  for (a,b,c,x,y,z),v in P.items():
   w=(phase*v).x
   if not w:continue
   key=(x,y,z);reduced=(a,max(b-c,0),max(c-b,0))
   sub.setdefault(key,{})[reduced]=sub.setdefault(key,{}).get(reduced,F.zero)+F(w)
  for deg,cd in sub.items():
   mon=RP.from_dict(cd)
   if mon:out+=mon*repeat_moment(deg,order,labels)
 return out
A,B=s.symbols('A B',real=True)
a=(RS(1),p);b=(RS(0),S)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def neg(a):return tuple(-z for z in a)
norm=s.symbols('K',real=True)
QQ={}
for d in [(1,0),(0,1)]:
 res={}
 for vs,Ix,labels in [([a,b,neg(b)],b,(1,0,0)),([b,a,neg(a)],a,(0,1,-1))]:
  ts=[t1,t2,t3];cx=sum(t*c[0] for t,c in zip(ts,vs));cy=sum(t*c[1] for t,c in zip(ts,vs))
  V=sum(t*dot(c,c) for t,c in zip(ts,vs))-cx*cx-cy*cy
  by=subterm([row[0] for row in gm],cx,cy,V,d,Ix)
  floor=min(k-max(sum(mon[3:]) for mon in P)-2 for k,P in by.items() if P)
  ceiling=max(by)-1
  for n in range(floor,ceiling+1):
   z=M(by,labels,n)
   res[n]=res.get(n,RP.zero)+z
 for n,z in res.items():
  if z:QQ[d,n]=s.factor(z.as_expr(A,B,s.Symbol('Z')))

assert set(QQ)=={((1,0),0),((0,1),0),((1,0),2),((0,1),2)}
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]
f4=[QQ[((1,0),0)]+s.Rational(513,3888),QQ[((0,1),0)]-s.Rational(432,3888)*(A+B)]
g4=[QQ[((1,0),2)]-s.Rational(1,3888)*(768*A*A+384*B*B+1280),QQ[((0,1),2)]]
R,V,Z=s.symbols('r v z')
def transform(row):
 subs=lambda a:s.Poly(s.expand(a.subs(A,R*B)),B)
 v=[]
 for j,c in enumerate(row):
  q=subs(c)
  assert all(e[0]%2==j for e,k in q.terms())
  v.append(s.Poly(sum(k*V**((e[0]-j)//2) for e,k in q.terms()),R,V).clear_denoms()[1])
 # scale both by same common denominator, not separately
 return [s.factor(sum(k*V**((e[0]-j)//2) for e,k in subs(c).terms())) for j,c in enumerate(row)]
rr=list(map(transform,[f2,f3,f4,g4]))
mm=[]
from itertools import combinations
for f,g in combinations(rr,2):
 x=s.Poly(s.cancel(f[0]*g[1]-f[1]*g[0]),R,V).clear_denoms()[1].primitive()[1].as_expr()
 mm.append(x)
print('degrees',[s.Poly(x,R,V).total_degree() for x in mm],flush=True)
gr=s.groebner(mm+[Z*V-1],Z,V,R,domain=s.QQ);assert list(gr)==[1]
print('zero-label S2,S3,C0,C2 rank-two at all v!=0',flush=True)

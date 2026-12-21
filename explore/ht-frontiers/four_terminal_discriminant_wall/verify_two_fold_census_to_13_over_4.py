import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H




import numpy as np
from itertools import product
from math import prod
RR,ZZ,KK,YY=ring('zz,kk,yy',s.ZZ)

M,N,J=170,57,24
SS=10**72
w=s.symbols('w')
Us=[s.Poly(u.as_expr().subs(z,s.Rational(8,25)+s.Rational(7,500)*w),x,w,k) for u in U]
du=lcm(*(int(c.q) for u in Us for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
localnorm=sum(F(abs(c)) for u in Us for c in u.coeffs())
B=F(7,10);Rmax=F(4)
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
ratio=F(7,100)
# On |z−8/25|<=1/5 and k<=47/97, |q|<4/5;
# hence the analytic tilt has absolute value <12. Use Cauchy at |w|=100/7.
assert F(38,25)*F(47,97)<F(4,5) and F(1,5)**3>F(1,144)
assert F(153,500)<F(4,13)<F(1,3)<F(167,500)
assert F(667,500)*F(47,97)<B and (1-B)**3>F(1,49)
jprod=Rmax**3+2*3*Rmax**2+6*Rmax
assert F(11,4)**4<58
et=58*Rmax**(N-1)/factorial(N-1)
Ec=8*12*58*unorm*jprod*ratio**(J+1)/(1-ratio)
E=Ec+8*localnorm*jprod*(58*tilt+7*et)+16*localnorm*Rmax**(N+6)*(N+3)**2*(M+1)*(N+1)*(J+1)/SS
eps=F(1,10**10);assert E<eps
print('uniform abs error including Cauchy tail',float(E),flush=True)
mom=[F(comb(2*i,i),4**i) for i in range(M+N+20)]
co=[F((2*m+1)*comb(2*m,m),4**m)*F(33,25)**m for m in range(M+1)]
from collections import defaultdict
pp=defaultdict(int);pairs={}
for j,u in enumerate(Us):
 for (ix,iw,ik),c in u.terms():
  key=(j,ix,iw)
  if key not in pairs:
   tab=[]
   for m in range(M+1):
    Cbase=co[m]
    for l in range(min(J-iw,m)+1):
     kl=Cbase*comb(m,l)*F(7,660)**l
     seq=[int(SS*kl*mom[ix+m+n]/(factorial(n)*(j+n+1))) for n in range(N+1)]
     tab.append((m,l,seq))
   pairs[key]=tab
  cu=int(c*du)
  for m,l,seq in pairs[key]:
   for n,a in enumerate(seq):pp[(iw+l,m+ik,n+j)]+=cu*a
P=RR.from_dict({m:a for m,a in pp.items() if a})
print('degrees',P.degrees(),flush=True)
D=P.diff(YY)-P;DD=D.diff(YY)-D
def axis_matrix(field,box):
 deg=tuple(field.degree(g) for g in RR.gens)
 X=np.zeros(tuple(d+1 for d in deg),dtype=object)
 for idx,c in field.items(): X[idx]=int(c)
 fac=du*SS
 for i in sorted(range(len(box)),key=lambda j:(box[j][0]!=box[j][1],deg[j])):
  (l,h),d=box[i],deg[i]
  T,k0=transf(d,s.Rational(l),s.Rational(h))
  if l==h:T=T[:1]
  X=np.moveaxis(np.tensordot(np.array(T,dtype=object),X,axes=(1,i)),0,i)
  fac*=k0
 return X,fac
def split_integer(A,axis):
 a=np.moveaxis(A,axis,0)
 d=len(a)-1;L=[a[0]*2**d];R=[a[-1]*2**d]
 for i in range(1,d+1):
  a=a[:-1]+a[1:];L.append(a[0]*2**(d-i));R.append(a[-1]*2**(d-i))
 return tuple(np.moveaxis(np.asarray(v,dtype=object),0,axis) for v in (L,R[::-1])),2**d
def certify(field,box,sg,tag):
 W,sc=axis_matrix(sg*field,box)
 S=[(W,sc,0)];bs=[];ii=0
 axes=[i for i,(l,h) in enumerate(box) if l!=h]
 while S:
  X,f,d=S.pop();l=F(min(X.flat),f)
  if l>eps:bs.append(l);continue
  if d>=17:print('failed',tag,d,float(l),flush=True);assert False
  ss,fac=split_integer(X,axes[d%len(axes)])
  S.extend((a,f*fac,d+1) for a in ss)
 print(tag,len(bs),float(min(bs)),flush=True)

def chart(a,b):
 return tuple(F(x)/(1+F(x)) for x in (a,b))
def fixed(x):return (F(x),F(x))
def wz(b):return (1/F(b)-F(8,25))/F(7,500)
def adaptive_or(fields,box,condition,tag,guardmax=16):
 # Every positive/negative coefficient enclosure is exact after the same error guard.
 boxes=[axis_matrix(f,box) for f in fields]
 axes=[i for i,(l,h) in enumerate(box) if l!=h]
 leaf=0;q=[(boxes,0,box)]
 while q:
  cells,d,cur=q.pop()
  signs=[1 if F(min(A.flat),den)>eps else -1 if F(max(A.flat),den)<-eps else 0 for A,den in cells]
  if condition(signs):leaf+=1;continue
  if tag=='central no common zero' and not signs[0] and not signs[1]:
   (A,sa),(B,sb)=cells
   assert sa==sb
   for u in [4,-4,8,-8,2,-2,16,-16,1,-1,32,-32,5,6,7,9,10,11,12,13,14,15]:
    C=4*A+u*B;g=eps*(4+abs(u))*sa
    if min(C.flat)>g or max(C.flat)<-g:
     leaf+=1;break
   else:C=None
   if C is not None:continue
  if d>=guardmax:
   print('FAILED',tag,[(float(l),float(h)) for l,h in cur],signs,flush=True)
   raise AssertionError(tag)
  axis=axes[d%len(axes)]
  L=[];R=[]
  for A,den in cells:
   (a,b),f=split_integer(A,axis);L.append((a,den*f));R.append((b,den*f))
  l,h=cur[axis];m=(l+h)/2
  q.append((R,d+1,cur[:axis]+((m,h),)+cur[axis+1:]))
  q.append((L,d+1,cur[:axis]+((l,m),)+cur[axis+1:]))
 print(tag,'exact leaf boxes',leaf,flush=True)


Z=(wz('3.25'),wz('3')); K=chart('.720','.8')
phase=(F(-4),F(0))
certify(D,(Z,K,(phase[0],phase[0])),-1,'strict left stationary-phase fence')
# Holomorphic k-error controls the exact derivative on real k by Cauchy.
eta=F(1,50)
assert (F(667,500))*(F(4,9)+eta)<B
Ecomplex=Ec+8*localnorm*jprod*(58*tilt+7*et)+16*localnorm*Rmax**(N+6)*(N+3)**2*(M+1)*(N+1)*(J+1)/SS
assert Ecomplex<F(1,10**12)
Lt=(1-KK)*P.diff(KK)+3*P
# |(1-k) ∂k E + 3 E| ≤ (1/eta+3)*Ecomplex.
eps=(1/eta+3)*F(1,10**12)
certify(Lt,(Z,K,phase),-1,'strict negative physical pin derivative at all stationary phases')
print('explicit cusp two-fold collar stationary fences certified',flush=True)

eps=F(1,10**9)
L,R=F('-2'),F('1')
for a,b,high in [('3','3.015','.768'),('3.015','3.06','.759'),('3.06','3.11','.749'),('3.11','3.16','.739'),('3.16','3.21','.729'),('3.21','3.25','.720')]:
 Z=(wz(b),wz(a));K=chart('0',high)
 certify(DD,(Z,K,fixed(L)),1,'early left curvature '+b)
 certify(DD,(Z,K,fixed(R)),-1,'early right curvature '+b)
 certify(D,(Z,K,(L,R)),-1,'early negative maximum slope '+b)
Z=(wz('3.25'),wz('3'));K=chart('.8','.94');L,R=F('-3'),F('2.5')
certify(P,(Z,K,(L,R)),-1,'late entire center negative')
certify(D,(Z,K,fixed(R)),-1,'late strict right slope')
certify(DD,(Z,K,fixed(R)),-1,'late strict right curvature')
certify(DD,((wz('3.15'),wz('3')),chart('.8','.82'),fixed(L)),1,'late early left curvature')
certify(D,((wz('3.25'),wz('3.15')),chart('.8','.82'),fixed(L)),1,'late early high-ratio left slope')
certify(D,(Z,chart('.82','.94'),fixed(L)),1,'late left slope')
print('explicit whole-fiber two-fold census certified through b=13/4',flush=True)


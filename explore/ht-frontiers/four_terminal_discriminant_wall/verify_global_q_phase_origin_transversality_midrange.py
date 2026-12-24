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










from fractions import Fraction as Q
from math import comb
qq,Ep=s.symbols('qq Ep')
qe=Q(162,215)
ratio=s.Rational(qe)
EtaPrime=(2*Ep-1-Ep**2/(1-qq))/(2*qq)
raw0=s.Poly(s.cancel((1+z)**5*U[0].as_expr().subs(k,qq/(1+z))),x)
mom=[Ep/(1-qq),(Ep/(1-qq)-1)/qq]
for j in range(raw0.degree()):
 mom.append(s.cancel(((1+j*(1+qq))*mom[-1]-s.Rational(2*j+1,2)*mom[-2])/(qq*s.Rational(2*j+1,2))))
F0=s.factor(s.cancel(sum(c*mom[i] for (i,),c in raw0.terms())))

m=s.symbols('m')

m,y=s.symbols('m y')
P=s.factor(s.cancel(F0.subs(Ep,1-qq*m)*3*qq/((1+z)**2*(1+z-qq)**2)))
def bez(expr,n):
 ex=s.Poly(expr,y)
 return [s.factor(sum(ex.nth(j)*s.binomial(k,j)/s.binomial(n,j) for j in range(k+1))) for k in range(n+1)]

U0=S0=s.cancel((1+z)**5*U[0].as_expr().subs(k,qq/(1+z)))
U1=s.cancel((1+z)**5*U[1].as_expr().subs(k,qq/(1+z)))
row=s.Poly(s.cancel((x*U0+U1)/2),x)
for j in range(len(mom)-2,row.degree()):
 mom.append(s.cancel(((1+j*(1+qq))*mom[-1]-s.Rational(2*j+1,2)*mom[-2])/(qq*s.Rational(2*j+1,2))))
F1=s.factor(s.cancel(sum(c*mom[i] for (i,),c in row.terms()).subs(Ep,1-qq*m)))
R=s.factor(s.cancel(F1*qq**2/((1+z)**2*(1+z-qq)**2)))

H=s.factor(s.cancel(R.subs(z,2*qq-1+2*(1-qq)*y)))

from fractions import Fraction as Q
from math import comb
Fh=s.factor(s.cancel(P.subs(z,2*qq-1+2*(1-qq)*y)/(4*(1-qq)**2)))
J=s.factor(s.cancel(H/(1-qq)**2))
K=s.factor(s.cancel(J-s.Rational(2,3)*Fh))

from fractions import Fraction as Q
from math import comb
from functools import lru_cache
import numpy as np
V=s.symbols('V')
F0lo=s.cancel(P.subs(m,s.S.Half+qq/16+qq**2*V)/qq)
Rlo=s.cancel(R.subs(m,s.S.Half+qq/16+qq**2*V)/qq**2)
def polydata(expr,mode):
 p=s.Poly(expr,qq,z if mode==0 else y,V if mode==0 else m)
 return tuple(max(int(i),0) for i in p.degree_list()),{e:Q(c) for e,c in p.terms()}
PL,RL,PH,RH=[polydata(e,k) for e,k in [(F0lo,0),(Rlo,0),(Fh,1),(J,1)]]
@lru_cache(None)
def bt(d,a,b):
 return [[sum(comb(k,j)*a**(k-j)*(b-a)**j*Q(comb(i,j),comb(d,j)) for j in range(min(i,k)+1)) for k in range(d+1)] for i in range(d+1)]
def bb(poly,a,b,zl,zh,ml,mh):
 (Dq,Dz,De),C=poly
 A=bt(Dq,a,b);Z=bt(Dz,zl,zh);V=bt(De,ml,mh)
 # Transform q first, then z. Keep exact interval signs, no floating lower bounds.
 X=[[ [sum(A[i][r]*C.get((r,j,k),0) for r in range(Dq+1)) for k in range(De+1)] for j in range(Dz+1)] for i in range(Dq+1)]
 T=[]
 for i in range(Dq+1):
  for j in range(Dz+1):
   W=[sum(Z[j][s]*X[i][s][k] for s in range(Dz+1)) for k in range(De+1)]
   T.extend(sum(v[k]*W[k] for k in range(De+1)) for v in V)
 return min(T),max(T)
@lru_cache(None)
def means(a):
 assert 0<=a<1
 v,B,M=Q(1),Q(0),Q(0)
 NN=320 if a<=Q('.8') else 800 if a<=Q('.94') else 1400
 for j in range(NN):
  B+=v;M+=v*Q(2*j+1,2*j+2);v*=a*Q(2*j+1,2*j+2)**2
 e=v/(1-a)
 return M/(B+e),(M+e)/B
@lru_cache(None)
def Vbounds(a):
 if a==0:return Q(1,32),Q(1,32)
 bounds=means(a)
 return tuple((c-Q(1,2)-a/16)/a**2 for c in bounds)
coef0=s.lambdify((qq,V),s.Poly(F0lo,z).all_coeffs(),'numpy')
coef1=s.lambdify((qq,m),s.Poly(Fh,y).all_coeffs(),'numpy')
# Each chart is accepted only after exact signs on both bracket faces and the
# whole enclosed phase-slope rectangle. Float estimates merely propose boxes.
def one(a,b,mode,count):
 F,Rr,coef=(PL,RL,coef0) if mode==0 else (PH,RH,coef1)
 get=Vbounds if mode==0 else means
 ml,mh=get(a)[0],get(b)[1]
 qc=(a+b)/2
 center=get(qc)
 rr=np.roots(coef(float(qc),float(sum(center)/2)))
 good=sorted(float(r.real) for r in rr if abs(r.imag)<1e-7 and 0<r.real<1)
 sign=[-1,1] if count==2 else [1]
 if len(good)!=count:return None
 wid=Q(1,5000)
 # endpoint cert on one q chart, with dyadic bracket widening.
 for d in range(9):
  trial=[]
  for root,w in zip(good,sign):
   r=Q(round(root*10**5),10**5)
   l,h=max(Q(0),r-wid*2**d),min(Q(1),r+wid*2**d)
   fl=bb(F,a,b,l,l,ml,mh);fh=bb(F,a,b,h,h,ml,mh)
   if not ((fl[1]<0 and fh[0]>0) if w<0 else (fl[0]>0 and fh[1]<0)):break
   v=bb(Rr,a,b,l,h,ml,mh);safe=-v[1] if w<0 else v[0]
   if safe<=0:break
   trial.append(safe)
  if len(trial)==count:return min(trial)
 return None
stats=[]
def certify(l,h,mode,ct,depth=0):
 val=one(l,h,mode,ct)
 if val is not None:
  stats.append((depth,val));return
 assert depth<12,(l,h,mode,ct)
 m0=(l+h)/2
 certify(l,m0,mode,ct,depth+1)
 certify(m0,h,mode,ct,depth+1)
certify(Q(0),Q(1,2),0,2)
print('low-q exact phase-derivative boxes',len(stats),max(v for v,_ in stats),float(min(w for _,w in stats)),flush=True)
stats=[]
certify(Q(1,2),Q('.9'),1,2)
print('all early and late origin phase derivatives to q=.9',len(stats),max(v for v,_ in stats),float(min(w for _,w in stats)),flush=True)
# The early origin, when present, is in y∈[0,.05] here.
for i in range(4):
 a,b=Q('.9')+Q('.008')*i/4,Q('.9')+Q('.008')*(i+1)/4
 ml,mh=means(a)[0],means(b)[1]
 assert bb(PH,a,b,Q('.05'),Q('.05'),ml,mh)[0]>0
 assert bb(RH,a,b,Q(0),Q('.05'),ml,mh)[1]<0
# On [.9,.908] the late origin is bracketed independently by its positive-left
# and negative-right signs; select it directly regardless of the q_O cutoff.
def late(a,b,depth=0):
 ml,mh=means(a)[0],means(b)[1];c=(a+b)/2;mm=means(c)
 rr=np.roots(coef1(float(c),float(sum(mm)/2)))
 root=max(float(r.real) for r in rr if abs(r.imag)<1e-7 and 0<r.real<1)
 for j in range(8):
  w=Q(1,5000)*2**j;v=Q(round(root*10**5),10**5)
  lo,hi=v-w,v+w
  if lo<=0 or hi>=1:continue
  f,g=bb(PH,a,b,lo,lo,ml,mh),bb(PH,a,b,hi,hi,ml,mh)
  if f[0]>0 and g[1]<0 and bb(RH,a,b,lo,hi,ml,mh)[0]>0:return 1
 assert depth<12
 mid=(a+b)/2
 return late(a,mid,depth+1)+late(mid,b,depth+1)
print('late-origin exact phase derivative boxes .9≤q≤.98',late(Q('.9'),Q('.98')),flush=True)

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








q0=s.Rational(162,215)

import numpy as np
from fractions import Fraction as F
from math import comb, factorial,lcm
Dq=s.symbols('Dq')
VV=[s.Poly(s.cancel((1+z)**5*u.as_expr().subs(k,Dq/(1+z))),x,z,Dq) for u in U]
common=s.factor(s.gcd_list([v.as_expr() for v in VV]))
print('common angular factor',common,flush=True)
C=(1+z)**2*(1+z-Dq)**2
V0=[s.Poly(s.cancel(v.as_expr()/C),x,z,Dq) for v in VV]
assert all(s.cancel(c.as_expr()*C-v.as_expr())==0 for c,v in zip(V0,VV))
print('degree of normalized source core', [v.degree_list() for v in V0],flush=True)


RS=s.Rational('.293753')+s.Rational('1.08564')*(Dq-s.Rational('.54'))+s.Rational('1.1725')*(Dq-s.Rational('.54'))**2
S0=[s.Poly(s.expand(v.as_expr().subs(z,z+RS)),x,z,Dq) for v in V0]
norm=max(sum(abs(F(c)) for v in S0 for c in v.coeffs()),sum(abs(F(c)) for v in S0 for c in (v.diff(Dq)+(s.Rational('1.05')-s.diff(RS,Dq))*v.diff(z)).coeffs()))
norm=max(norm,sum(abs(F(c)) for v in S0 for c in v.diff(z).coeffs()))
M,N=93,44
L0=2**(4*M+2*max(v.degree(x) for v in S0)+2*N+8)*factorial(N+4)
gq=s.Poly(s.Rational('1.05')-s.diff(RS,Dq),Dq)
den1=lcm(*(int(c.q) for c in gq.coeffs()))
den0=lcm(*(int(c.q) for v in S0 for c in v.coeffs()))
S=L0*den0*den1
mu=[F(comb(2*n,n),4**n) for n in range(M+N+20)]
from functools import lru_cache
@lru_cache(None)
def block(i,j,n,m):
 return S*(2*n+1)*mu[n]*mu[i+n+m]/((m+j+1)*factorial(m))
from collections import defaultdict
A=defaultdict(int)
for j,u in enumerate(S0):
 for (i,g,l),c in u.terms():
  for n in range(M+1):
   for m in range(N+1):
    v=F(c)*block(i,j,n,m)
    assert v.denominator==1
    A[g,l+n,m+j]+=int(v)
D=defaultdict(int);E=defaultdict(int);T=defaultdict(int);B=defaultdict(int)
for (i,j,l),v in A.items():
 if i:D[i-1,j,l]+=i*v
 if j:T[i,j-1,l]+=j*v
 if i:
  for (j2,),c in gq.terms():
   w=F(c)*i*v;assert w.denominator==1
   T[i-1,j+j2,l]+=int(w)
 B[i,j,l]-=v
 if l:B[i,j,l-1]+=l*v
for (i,j,l),v in B.items():
 E[i,j,l]-=v
 if l:E[i,j,l-1]+=l*v
Qmax=F('.59');Xmax=F(3)
a=M+1
tilt_err=(2*a+1)*Qmax**a/(1-Qmax)+2*Qmax**(a+1)/(1-Qmax)**2
qtilt_err=Qmax**(a-1)*((2*a*a+a)/(1-Qmax)+(4*a+1)*Qmax/(1-Qmax)**2+2*Qmax*(1+Qmax)/(1-Qmax)**3)
phase_err=Xmax**(N-1)/factorial(N-1)/(1-Xmax/N)
assert (1-Qmax)**3>F(1,25)
assert (1-Qmax)**5>F(9,4096)
err=norm*(2100*(tilt_err+qtilt_err)+4100*phase_err)
print('exact normalized upper tail',float(err),flush=True)
@lru_cache(None)
def tr(d,lo,hi):
 D=lcm(lo.denominator,hi.denominator)
 a,b=int(lo*D),int((hi-lo)*D)
 L=lcm(*(comb(d,k) for k in range(d+1)))
 aa=[a**i for i in range(d+1)];bb=[b**i for i in range(d+1)];dd=[D**i for i in range(d+1)]
 M=[[sum(comb(k,j)*aa[k-j]*bb[j]*(L//comb(d,j))*comb(i,j) for j in range(min(i,k)+1))*dd[d-k] for k in range(d+1)] for i in range(d+1)]
 return M,D**d*L
def tensor(D):
 dim=tuple(max(i[j] for i in D)+1 for j in range(3))
 M=np.zeros(dim,dtype=object)
 for i,v in D.items():M[i]=v
 return M,dim
Ax,Bx,Dx,Ex,Tx=[tensor(f) for f in (A,B,D,E,T)]
def lower(T,Z,Q0,P,sg=1):
 assert max(map(abs,Z))<1 and Q0[0]>=0 and Q0[1]<=Qmax and max(map(abs,P))<=Xmax
 curr,dim=T;fac=S
 for ax,hh in enumerate((Z,Q0,P)):
  L,D=tr(dim[ax]-1,*hh)
  if hh[0]==hh[1]:L=L[:1]
  curr=np.moveaxis(np.tensordot(np.array(L,dtype=object),curr,axes=(1,ax)),0,ax)
  fac*=D
 return F(min(sg*v for v in curr.flat),fac)-err
I=lambda a,b:(F(str(a)),F(str(b)))
Zint=lambda a,b:(1/F(str(b)),1/F(str(a)))
point=lambda x:I(x,x)

def chk(rest,sg,Z,Qp,Xp,label):
 l=lower(rest,Z,Qp,Xp,sg)
 print(label,float(l),flush=True)
 assert l>0
for q0,q1,e in [(.45,.51,.00032),(.51,.535,.000095),(.535,.545,.000025),(.545,.58,.000075)]:
 Qp=I(q0,q1);Z=I(-e,e)
 chk(Ax,-1,point(-e),Qp,point(0),'early origin lower curved pin fence')
 chk(Ax,+1,point(e),Qp,point(0),'early origin upper curved pin fence')
 if q1<=.535:
  chk(Ax,-1,Z,Qp,point(-2.5),'strict negative phase witness excludes any double minimum here')
 if q0==.535:
  chk(Bx,-1,Z,Qp,point(-2.7),'ordinary minimum left slope')
  chk(Bx,+1,Z,Qp,point(-2.2),'ordinary minimum right slope')
  chk(Dx,+1,Z,Qp,point(0),'positive z derivative at early origin')
  chk(Dx,+1,Z,Qp,I(-2.7,-2.2),'positive z derivative in the moving minimum bracket')
  chk(Tx,-1,Z,Qp,point(0),'early origin z derivative exceeds 1.05')
  chk(Tx,+1,Z,Qp,I(-2.7,-2.2),'actual negative minimum height strict up derivative')
 if q0==.545:
  Qcuts=[.545,.553,.563,.572,.58]
  for a,b in zip(Qcuts,Qcuts[1:]):
   qp=I(a,b)
   chk(Bx,-1,Z,qp,point(-2.7),'late negative left slope')
   chk(Ex,+1,Z,qp,point(-2.7),'late positive left curvature')
   chk(Ex,-1,Z,qp,point(-.75),'late negative right curvature')
   for l,h in [(-2.7,-2.3),(-2.3,-1.8),(-1.8,-1.25),(-1.25,-.75)]:
    chk(Ax,+1,Z,qp,I(l,h),'late positive stationary range')
assert RS.subs(Dq,s.Rational('.45'))+s.Rational('.00032')<s.Rational(1)/s.Rational('4.754')
assert RS.subs(Dq,s.Rational('.58'))-s.Rational('.000075')>s.Rational(1)/s.Rational('2.9697')
print('complete exact single distant minimum intersection guards',flush=True)

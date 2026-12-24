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

S0=V0
norm=max(sum(abs(F(c)) for v in S0 for c in v.coeffs()),sum(abs(F(c)) for v in S0 for c in v.diff(z).coeffs()))
M,N=82,36
L0=2**(4*M+2*max(v.degree(x) for v in S0)+2*N+8)*factorial(N+4)
den0=lcm(*(int(c.q) for v in S0 for c in v.coeffs()))
S=L0*den0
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
D=defaultdict(int);B=defaultdict(int)
for (i,j,l),v in A.items():
 if i:D[i-1,j,l]+=i*v
 B[i,j,l]-=v
 if l:B[i,j,l-1]+=l*v
Qmax=F('.62');Xmax=F(2)
tilt_err=(2*M+3)*Qmax**(M+1)/(1-Qmax)+2*Qmax**(M+2)/(1-Qmax)**2
phase_err=Xmax**N/factorial(N)/(1-Xmax/(N+1))
assert (1-Qmax)**3>F(1,25)
err=norm*40*(8*tilt_err+5*phase_err)
print('exact uniform source/phase/z sign absolute tail',float(err),flush=True)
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
Ax,Bx,Dx=[tensor(f) for f in (A,B,D)]
def lower(T,Z,Q0,P,sg=1):
 assert Z[0]>=0 and Z[1]<1 and Q0[0]>=0 and Q0[1]<=Qmax and max(map(abs,P))<=Xmax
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
Dtests=[
 ('cusp broad',Zint(2.9697,3.25),I(.54,.6),I(-1.68,0)),
 ('mid broad',Zint(3.25,4.82),I(.35,.60),I(-1.8,.5)),
 ('middle-2 broad',Zint(4.82,6),I(0,.50),I(-.8,.5)),
 ('middle-3 broad',Zint(6,20),I(0,.46),I(-.75,.25)),
 ('far broad',(F(0),1/F('20')),I(0,.28),I(-.35,-.1))]
for n,Z,Q0,P in Dtests:
 v=lower(Dx,Z,Q0,P);assert v>0
 print(n,'positive source z-derivative q fixed',float(v),flush=True)
T=[
 (3.25,3.5,.532,.567,-1,-.65,-.80),
 (3.5,3.8,.511,.546,-.82,-.55,-.68),
 (3.8,4.2,.486,.525,-.73,-.48,-.58),
 (4.2,4.55,.468,.500,-.64,-.43,-.51),
 (4.55,4.82,.454,.480,-.59,-.39,-.49)]
for a,b,c,d,l,h,p in T:
 Z,Q0,PH=Zint(a,b),I(c,d),I(-1.65,.5)
 zl,zh=PH; phases=[(zl+(zh-zl)*i/8,zl+(zh-zl)*(i+1)/8) for i in range(8)]
 def verify_left(Z,Q0,j=0):
  lp=point(-1.65)
  if lower(Bx,Z,Q0,lp)>0 or lower(Ax,Z,Q0,lp,-1)>0 or lower(Ax,Z,Q0,lp)>0: return 1
  assert j<8,(a,b,Z,Q0,j)
  def halves(r):
   l,h=r; m=(l+h)/2
   return [(l,m),(m,h)]
  if j%2:return sum(verify_left(Z,Q,j+1) for Q in halves(Q0))
  return sum(verify_left(ZZ,Q0,j+1) for ZZ in halves(Z))
 left_boxes=verify_left(Z,Q0)
 vals=[lower(Bx,Z,Q0,point(.5),-1),lower(Ax,Z,point(c),point(p)),min(lower(Ax,Z,point(d),pp,-1) for pp in phases)]
 print('left face: nonzero source or strictly inward slope',left_boxes,flush=True)
 print('independent max existence/phase fence',a,b,*map(float,vals),flush=True)
 assert min(vals)>0

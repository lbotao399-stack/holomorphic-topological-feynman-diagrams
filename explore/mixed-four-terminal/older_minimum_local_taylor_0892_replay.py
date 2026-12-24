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


UN=sum((sum(map(abs,u.coeffs()))+sum(map(abs,u.diff(z).coeffs()))+sum(map(abs,u.diff(k).coeffs()))) *(9**j+(j*9**(j-1) if j else 0)+(j*(j-1)*9**(j-2) if j>=2 else 0)) for j,u in enumerate(U))
assert UN < 3*10**7
import numpy as np
# Taylor in q relative to a chart center, not in q*x over its full range.
RR,ZZ,KK,PP=ring('zz,kk,pp',s.ZZ)
S=10**52
def Taylor(B0,B1,T0,T1,x0,x1):
 B0,B1,T0,T1,x0,x1=map(F,[B0,B1,T0,T1,x0,x1])
 za,zb=1/B1,1/B0
 ka,kb=T0/(1+T0),T1/(1+T1)
 zc,kc,pc=(za+zb)/2,(ka+kb)/2,(x0+x1)/2
 # no loss by a rational rounded center in q and xi
 q0=F(int(1000*(1+zc)*kc),1000); xi0=F(int(100*pc),100)
 dr=max(abs(x0-xi0),abs(x1-xi0))
 qr=max(abs((1+za)*ka-q0),abs((1+zb)*kb-q0))/(1-q0)
 J,N,L,Q=23,25,69,1550
 eps=F(1,10**9)
 assert 0<q0<F(9,10) and (1+zb)*kb<F(9,10)
 assert max(abs(x0),abs(x1))<=9 and dr<=F(7,10) and qr<F(1,10)
 assert 10**11*(30*(J+2)**2*qr**J/(1-qr)**3+100*dr**(N-1)/factorial(N-1)+100*abs(xi0)**(L+1)/factorial(L+1))<eps/2,(float(qr),float(dr))
 # Fixed-point rational coefficient enclosures with conservative error clip.
 # beta moments <= 1. Base terms b_l=(p)_l q0^l/l! positive.
 # To avoid rounding growth at early large ratios, generate b_l exactly.
 nx=max(u.degree(x) for u in U)
 e=[xi0**l/factorial(l) for l in range(L+1)]
 EE=[int(z*S) for z in e]
 ea=sum(map(abs,e))
 assert ea<3000
 # All inserts p<=3/2+J and all needed x powers, precomputed.
 Mx=nx+J+N+L+2
 mus=[comb(2*n,n)*S//4**n for n in range(Mx+Q+2)]
 M=[]
 for j in range(J+1):
  lo=hi=S
  aa=[lo]
  width=0
  for l in range(Q+1):
   den=q0.denominator*2*(l+1)
   num=q0.numerator*(2*j+3+2*l)
   lo=lo*num//den
   hi=(hi*num+den-1)//den
   width+=hi-lo
   aa.append(lo)
  rat=q0*F(2*j+3+2*Q,2*(Q+1)); assert rat<1
  tail=F(hi,S)/(1-rat)
  assert tail<F(1,10**24), (j,float(tail))
  assert width < 10**25
  assert sum(aa)<10**25*S
  M.append([sum(v*m for v,m in zip(aa[:-1],mus[n:]))//S for n in range(Mx+1)])
 # use ZZ rings with phase deviation pp and exact rational q0 factored separately:
 den=q0.denominator
 dq=den*(1+ZZ)*KK-int(q0*den)
 powers=[dq**j for j in range(J+1)]
 C0=den**J*100**3
 P=RR.zero
 @lru_cache(None)
 def part(ix,j0):
  partial=RR.zero
  for n in range(J+1):
   e0=F(s.binomial(s.Rational(1,2)+n,n))
   T=RR.zero
   for m in range(N+1):
    b=sum(c*M[n][ix+n+m+l]//(j0+m+l+1) for l,c in enumerate(EE))//S
    T+=int(e0*b/factorial(m))*PP**m
   partial+=T*powers[n]*den**(J-n)
  return partial*(int(100*xi0)+100*PP)**j0*100**(3-j0)
 for j0,u in enumerate(U):
  for (ix,iz,ik),v in u.terms():
   P+=part(ix,j0)*int(v)*ZZ**iz*KK**ik
 # Conservative rounding bound: all scalar moment errors before multiplying
 # by J's binomial coefficient are below 1e-20; contract with actual dq in local box.
 assert (ea*(F(Q+2+2*10**25,S)+F(1,10**24))+F((L+1)*(10**25+1)+1,S))<F(1,10**20)
 return P,C0*S,xi0,eps

charts=[
 (".796",".796","1.209","1.215","-7.25","-6.48","-6.84"),
 (".796",".820","1.193","1.216","-7.42","-6.40","-6.98"),
 (".820",".832","1.186","1.200","-7.56","-6.70","-7.13"),
 (".832",".844","1.177","1.192","-7.68","-6.80","-7.24"),
 (".844",".856","1.169","1.184","-7.81","-6.94","-7.36"),
 (".856",".862","1.165","1.174","-7.78","-7.17","-7.50"),
 (".862",".868","1.160","1.170","-7.88","-7.23","-7.55"),
 (".868",".874","1.155","1.166","-7.99","-7.33","-7.64"),
 (".874",".880","1.150","1.161","-8.09","-7.42","-7.72"),
 (".880",".886","1.145","1.157","-8.25","-7.49","-7.83"),
 (".886",".886","1.146","1.151","-8.22","-7.64","-7.88"),
 (".886",".892","1.140","1.151","-8.23","-7.62","-7.98"),

]
for L,H,B0,B1,a,b,s0 in charts:
 print('chart',L,H,B0,B1,flush=True)
 P,sc,pc,eps=Taylor(B0,B1,L,H,a,b)
 if F(L)<F('.886'):
  d,w=1000*(1-KK),237-367*KK
 else:
  d,w=1000,119
 D=d*P.diff(PP)-w*P
 E=d*D.diff(PP)-w*D
 Z=P.diff(ZZ)
 Kd=P.diff(KK)
 def sign(tag,Q,sg,n,B0,B1,L,H,a,b):
  B0,B1,L,H,a,b=map(s.Rational,[B0,B1,L,H,a,b])
  bd=((1/B1,1/B0),(L/(1+L),H/(1+H)),(a-s.Rational(pc),b-s.Rational(pc)))
  dd=tuple(Q.degree(g) for g in RR.gens)
  M=np.zeros(tuple(d+1 for d in dd),dtype=object)
  for ex,c in Q.items(): M[ex]=int(c)
  fac=sc
  for ax in sorted((0,1,2),key=lambda ax: bd[ax][0]!=bd[ax][1]):
   l,h=bd[ax]
   T,k0=transf(dd[ax],l,h)
   if l==h:T=T[:1]
   M=np.moveaxis(np.tensordot(np.array(T,dtype=object),M,axes=(1,ax)),0,ax)
   fac*=k0
  low=F(min(sg*i for i in M.flat),n*fac)
  print(tag,float(low),flush=True)
  assert low>eps
 sign('F_z',Z,-1,1,B0,B1,L,H,a,b)
 sign('F_k',Kd,1,1,B0,B1,L,H,a,b)
 sign('left weighted D',D,-1,1000,B0,B1,L,H,a,a)
 sign('right weighted D',D,1,1000,B0,B1,L,H,b,b)
 sign('weighted curvature',E,1,1000000,B0,B1,L,H,a,b)
 sign('high ratio full F',P,1,1,B1,B1,L,H,a,b)
 sign('low ratio sampled F',P,-1,1,B0,B0,L,H,s0,s0)

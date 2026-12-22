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
RR,KK,PP=ring('kk,pp',s.ZZ)
# Physical fixed b=6/5; no b-dependent or phase-dependent numerical gauge.
T0,T1=map(F,['.8150','.8153'])
X0,X1=map(F,['-7.15','-6.90'])
Z0=F(5,6)
k0,k1=T0/(1+T0),T1/(1+T1)
qlo,qhi=(1+Z0)*k0,(1+Z0)*k1
q0=F(823,1000); xi0=F(-351,50)
dr=max(abs(X0-xi0),abs(X1-xi0))
qr=max(abs(qlo-q0),abs(qhi-q0))/(1-q0)
assert F(0)<q0<F(5,6) and qhi<F(5,6) and dr< F(1,5) and qr<F(1,100)
J,N,L,Qcut=12,18,69,820
S=10**72
Uz=[s.Poly(u.as_expr().subs(z,s.Rational(Z0)),x,k) for u in U]
du=lcm(*(int(v.q) for u in Uz for v in u.coeffs()))
unorm=sum(F(abs(v)) for u in Uz for v in u.coeffs())
assert unorm<F(4320000) and max(u.degree(k) for u in Uz)<=5
# Uniform truncation budgets for F, F_xi, F_xixi, and F_k.
qh=qr; n=J+1
H0=qh**n*(F(2*n+1)/(1-qh)+2*qh/(1-qh)**2)
H1=qh**J*(F(n*(2*n+1))/(1-qh)+(4*n+1)*qh/(1-qh)**2+2*qh*(1+qh)/(1-qh)**3)
el=abs(xi0)**(L+1)/factorial(L+1)
E=[2*el+2*dr**(N-r+1)/factorial(N-r+1) for r in range(3)]
V=[8**3,8**3+3*8**2,8**3+6*8**2+6*8]
roundoff=unorm*(J+1)*(N+1)*2*(J+1)*(N+3)**2*8**3*(F(2*J+1,10**32)+F(1,S))
errs=[unorm*V[r]*(15*E[r]+30*H0)+roundoff for r in range(3)]
errs.append(unorm*V[0]*(325*E[0]+150*H0+330*H1)+roundoff)
assert max(errs)<F(1,10**9), tuple(map(float,errs))
print('explicit abs errors F,Fxi,Fxixi,Fk',*map(float,errs),flush=True)
nx=max(u.degree(x) for u in Uz)
Z=[xi0**l/factorial(l) for l in range(L+1)]
ZE=[int(z*S) for z in Z]
ea=sum(map(abs,Z));assert ea<3000
Mx=nx+J+N+L+2
mus=[comb(2*n,n)*S//4**n for n in range(Mx+Qcut+2)]
moment=[]
for j in range(J+1):
 lo=hi=S;aa=[lo];width=0
 for l in range(Qcut+1):
  den=q0.denominator*2*(l+1)
  num=q0.numerator*(2*j+3+2*l)
  lo=lo*num//den;hi=(hi*num+den-1)//den
  width+=hi-lo;aa.append(lo)
 rat=q0*F(2*j+3+2*Qcut,2*(Qcut+1));assert rat<1
 tail=F(hi,S)/(1-rat)
 assert tail<F(1,10**36),(j,tail)
 assert width<10**25 and sum(aa)<10**25*S
 moment.append([sum(v*m for v,m in zip(aa[:-1],mus[n:]))//S for n in range(Mx+1)])
assert ea*(F(2*10**25+1,S)+F(1,10**36))+F((L+1)*(10**25+1)+1,S)<F(1,10**32)
dn=lcm(q0.denominator,6)
dq=(11*dn//6)*KK-int(q0*dn)
powers=[dq**j for j in range(J+1)]
@lru_cache(None)
def part(ix,j0):
 P=RR.zero
 for n in range(J+1):
  e0=F(s.binomial(s.Rational(1,2)+n,n)); T=RR.zero
  for m in range(N+1):
   v=sum(c*moment[n][ix+n+m+l]//(j0+m+l+1) for l,c in enumerate(ZE))//S
   T+=int(e0*v/factorial(m))*PP**m
  P+=T*powers[n]*dn**(J-n)
 return P*(int(100*xi0)+100*PP)**j0*100**(3-j0)
Poly=RR.zero
for j0,u in enumerate(Uz):
 for (ix,ik),v in u.terms():
  Poly+=part(ix,j0)*int(v*du)*KK**ik
SC=du*dn**J*100**3*S
fields=[Poly,Poly.diff(PP),Poly.diff(PP).diff(PP),Poly.diff(KK)]

def sign(tag,index,sg,a,b,l,h):
 P=fields[index]; bd=((s.Rational(a/(1+a)),s.Rational(b/(1+b))),(s.Rational(l-xi0),s.Rational(h-xi0)))
 deg=tuple(P.degree(g) for g in RR.gens)
 V=np.zeros(tuple(j+1 for j in deg),dtype=object)
 for ex,c in P.items():V[ex]=int(c)
 fac=SC
 for x in sorted((0,1),key=lambda z:bd[z][0]!=bd[z][1]):
  ll,hh=bd[x];T,d=transf(deg[x],ll,hh)
  if ll==hh:T=T[:1]
  V=np.moveaxis(np.tensordot(np.array(T,dtype=object),V,axes=(1,x)),0,x)
  fac*=d
 low=F(min(sg*v for v in V.flat),fac)-errs[index]
 print(tag,'strict lower diagnostic',float(low),flush=True)
 assert low>0,(tag,low)
sign('left actual F_xi face',1,-1,T0,T1,X0,X0)
sign('right actual F_xi face',1,1,T0,T1,X1,X1)
sign('actual positive curvature throughout',2,1,T0,T1,X0,X1)
sign('actual positive pin derivative throughout',3,1,T0,T1,X0,X1)
sign('negative earlier sample of stationary box',0,-1,T0,T0,F(-7),F(-7))
sign('positive entire later stationary box',0,1,T1,T1,X0,X1)
print('all six exact directed predicates pass: actual transverse negative-phase fold in (.8150,.8153)',flush=True)

Vz=[s.Poly(((1+z)*s.diff(u.as_expr(),z)-k*s.diff(u.as_expr(),k)).subs(z,s.Rational(Z0)),x,k) for u in U]
assert max(v.degree(x) for v in Vz)<=nx and max(v.degree(k) for v in Vz)<=5
duV=lcm(*(int(e.q) for v in Vz for e in v.coeffs()))
normV=sum(F(abs(e)) for v in Vz for e in v.coeffs())
assert duV==7776
PolyV=RR.zero
for j0,v in enumerate(Vz):
 for (ix,ik),e in v.terms():
  PolyV+=part(ix,j0)*int(e*duV)*KK**ik
fields.append(duV*KK*Poly.diff(KK)+du*PolyV)
errs.append(duV*(k1*errs[3]+normV/unorm*errs[0]))
assert errs[4]/duV < F(31,10**18)
sign('endpoint (1+z) H_z negative, scaled by duV',4,-1,T0,T1,X0,X1)
print('PASS: exact endpoint inward derivative gate',flush=True)

Flo,Fhi=F(8151297,10000000),F(4075649,5000000)
sample=F(-4701140661,671088640)
station_a,station_b=F(-1175288799,167772160),F(-2350577593,335544320)
assert T0<Flo<Fhi<T1 and X0<station_a<station_b<X1 and X0<sample<X1
sign('strict negative at earlier time sample',0,-1,Flo,Flo,sample,sample)
sign('later derivative below zero at left bracket endpoint',1,-1,Fhi,Fhi,station_a,station_a)
sign('later derivative above zero at right bracket endpoint',1,1,Fhi,Fhi,station_b,station_b)
sign('positive on the later closed stationary bracket',0,1,Fhi,Fhi,station_a,station_b)
print('PASS: fixed endpoint fold strictly between 8151297/10000000 and 4075649/5000000',flush=True)

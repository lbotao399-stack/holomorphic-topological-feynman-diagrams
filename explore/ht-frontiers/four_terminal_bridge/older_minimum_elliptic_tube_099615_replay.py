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


UN=sum((sum(map(abs,u.coeffs()))+sum(map(abs,u.diff(z).coeffs()))+sum(map(abs,u.diff(k).coeffs()))) *(32**j+(j*32**(j-1) if j else 0)+(j*(j-1)*32**(j-2) if j>=2 else 0)) for j,u in enumerate(U))
assert UN < 2*10**9
import numpy as np
# Taylor in q relative to a chart center, not in q*x over its full range.

RR,UU,KK,VV=ring('uu,kk,vv',s.ZZ)
S=10**215
def tube(T0,T1,Z0,Z1,X0,X1,RZ,RX,ZA,XA,J,N,L,Q):
 T0,T1,Z0,Z1,X0,X1,RZ,RX,ZA,XA=map(F,[T0,T1,Z0,Z1,X0,X1,RZ,RX,ZA,XA])
 ka,kb=T0/(1+T0),T1/(1+T1); kc,kr=(ka+kb)/2,(kb-ka)/2
 za,zb=min(Z0,Z1)-RZ,max(Z0,Z1)+RZ
 xa,xb=min(X0,X1)-RX,max(X0,X1)+RX
 zc,zr=(Z0+Z1)/2,(Z1-Z0)/2
 xc,xr=(X0+X1)/2,(X1-X0)/2
 ZP=[ZA,F(-2044,10**9),F(144,10**9),F(-13,10**9),F(1867,10**9)]
 XP=[XA,F('.23720'),F('.05844'),F('.01535'),F('.00359')]
 dzp=sum((j+2)*abs(c) for j,c in enumerate(ZP));dxp=sum((j+2)*abs(c) for j,c in enumerate(XP))
 assert abs(zr)>dzp and abs(xr)>dxp
 q0=F(int(10000*(1+zc+ZA)*kc),10000); xi0=F(int(100*(xc+XA)),100)
 dr=max(abs(xa-xi0),abs(xb-xi0))
 qr=max(abs((1+za)*ka-q0),abs((1+zb)*kb-q0))/(1-q0)
 eps=F(1,10**15)
 assert 0<q0<F(199,200) and (1+zb)*kb<F(199,200)
 assert max(abs(xa),abs(xb))<=32 and dr<=6 and qr<F(27,100)
 err=10**14*(50*(J+2)**2*qr**J/(1-qr)**3+100*dr**(N-1)/factorial(N-1)+100*abs(xi0)**(L+1)/factorial(L+1))
 print('q, phase radii and tail',float(qr),float(dr),float(err),flush=True)
 assert err<eps/2
 nx=max(u.degree(x) for u in U)
 e=[xi0**l/factorial(l) for l in range(L+1)]
 EE=[int(v*S) for v in e]; ea=sum(map(abs,e))
 assert ea<10**13
 Mx=nx+J+N+L+2
 # Elliptic master reduction: all moments here are unnormalized beta
 # integrals, a harmless common factor of pi in the physical source.
 e0=1-q0
 def logs(n):
  mu=0
  while n>=2:n/=2;mu+=1
  while n<1:n*=2;mu-=1
  def ls(x):
   y=(x-1)/(x+1);p=2*y;u=p
   for j in range(400):
    p*=y*y;u+=p/(2*j+3)
   return u, u+abs(p*y*y)*2/(1-y*y)
  a,b=ls(n); c,d=ls(F(2))
  return (a+mu*c,b+mu*d) if mu>=0 else (a+mu*d,b+mu*c)
 LL,LU=logs(16/e0); Lm=(LL+LU)/2
 H=190; ca=F(1); rrh=F(0); KS=ES=F(0); KL=EL=F(0)
 for n in range(H+1):
  KL+=ca
  KS-=ca*rrh
  EL+=(e0-2*q0*n)*ca
  ES+=((2*q0*n-e0)*rrh+2*q0)*ca
  ca*=e0*F((2*n+1)**2,4*(n+1)**2)
  rrh+=F(2,(2*n+1)*(n+1))
 KA=KL*Lm+KS; EA=EL*Lm+ES
 tail=4*(LU+10)*(H+3)*e0**(H+1)/(1-e0)**2
 base=max(abs(KL),abs(EL))*(LU-LL)/2+tail
 def plus(a,b):return a[0]+b[0],a[1]+b[1]
 def times(k,a):return k*a[0],k*a[1]
 arr={-1:(F(0),F(1)),0:(F(1),F(0))}
 for n in range(J+1):
  v=F(2*n+1,2)
  arr[n+1]=times(1/(v*e0),plus(times((v-F(1,2))*(1+e0),arr[n]),times(1-v,arr[n-1])))
 for n in range(-1,-Mx-1,-1):
  v=F(2*n+1,2)
  arr[n-1]=times(1/(v-1),plus(times((v-F(1,2))*(1+e0),arr[n]),times(-v*e0,arr[n+1])))
 M=[[] for _ in range(J+1)]
 mE=F(0); amag=0
 for m in range(Mx+1):
  for j in range(J+1):
   c1,c2=arr[j+1]
   M[j].append(int(S*(c1*KA+c2*EA)))
   mE=max(mE,(abs(c1)+abs(c2))*base+F(1,S))
   amag=max(amag,abs(M[j][-1])//S+1)
  if m<Mx:
   arr={n:times(1/q0,plus(arr[n],times(-1,arr[n-1]))) for n in range(-Mx+m,J+2)}
 print('elliptic base, master errors',float(base),float(mE),flush=True)
 assert ea*mE+F((L+1)*amag+1,S)<F(1,10**26)
 D=lcm(*(a.denominator for a in [zc,zr,RZ,kc,kr,xc,xr,RX,q0,xi0,*ZP,*XP]))
 Zn=int(D*zc)+int(D*zr)*KK+int(D*RZ)*UU+(1-KK**2)*sum(int(D*c)*KK**j for j,c in enumerate(ZP))
 Kn=int(D*kc)+int(D*kr)*KK
 Xn=int(D*xc)+int(D*xr)*KK+int(D*RX)*VV+(1-KK**2)*sum(int(D*c)*KK**j for j,c in enumerate(XP))
 dq=(D+Zn)*Kn-int(D*D*q0)
 dp=Xn-int(D*xi0)
 maxpin=max(iz+ik for u in U for (ix,iz,ik),v in u.terms())
 # Assemble in un-sheared q,phase monomials first to combine the small numerator.
 nz=max(u.degree(z) for u in U); nk=max(u.degree(k) for u in U)
 zps=[Zn**i for i in range(nz+1)]; kps=[Kn**i for i in range(nk+1)]
 xps=[Xn**i for i in range(4)]; dps=[dp**m for m in range(N+1)]
 da=[D**(N-m) for m in range(N+1)]
 trim=(7,56,10)
 def wt(poly):return sum(abs(int(c))*(1+sum(e))**2 for e,c in poly.items())
 def trunc(poly):
  lo={e:c for e,c in poly.items() if all(i<=d for i,d in zip(e,trim))}
  hi={e:c for e,c in poly.items() if e not in lo}
  return RR.from_dict(lo),wt(hi)
 def qround(poly,den):
  R={}
  E=0
  for e,c in poly.items():
   u,v=divmod(c,den)
   if u:R[e]=u
   if v:E+=(1+sum(e))**2
  return RR.from_dict(R),E
 dpwt,dqwt=F(wt(dp),D),F(wt(dq),D*D)
 P=RR.zero; Perr=0
 ens=[F(s.binomial(s.Rational(1,2)+n,n)) for n in range(J+1)]
 pinD=D**maxpin
 for j0,u in enumerate(U):
  terms={}
  for (ix,iz,ik),v in u.terms():
   terms[ix]=terms.get(ix,RR.zero)+int(v)*zps[iz]*kps[ik]*D**(maxpin-iz-ik)
  PP=RR.zero; Epp=0
  for m in range(N,-1,-1):
   QQ=RR.zero; Eqq=0
   fac=factorial(m)
   for n in range(J,-1,-1):
    Lm=RR.zero
    for ix,v in terms.items():
     bm=sum(c*M[n][ix+n+m+l]//(j0+m+l+1) for l,c in enumerate(EE))//S
     Lm+=int(ens[n]*bm/fac)*v
    A,dx1=qround(QQ*dq,D*D)
    B,dx2=qround(Lm,pinD)
    QQ,dx=trunc(A+B)
    Eqq=dqwt*Eqq+dx+dx1+dx2
   A,dx1=qround(PP*dp,D)
   PP,dx=trunc(A+QQ)
   Epp=dpwt*Epp+Eqq+dx+dx1
  arg=xps[j0]; ad=D**j0
  A,dx1=qround(PP*arg,ad)
  pc,dx=trunc(A)
  Perr+=F(wt(arg),ad)*Epp+dx+dx1
  P+=pc
 scale=S
 errnorm=max(F(1,1),1/RZ,(1+(abs(zr)+dzp)/RZ+(abs(xr)+dxp)/RX)/kr,1/RX**2+2/RX+1)
 pbound=F(Perr,scale)*errnorm
 print('tensor degrees, Horner tail',*[P.degree(x) for x in RR.gens],float(pbound),flush=True)
 assert pbound<eps/10
 # lambda(k)=.615-1.052*k. Derivatives here are in normalized tube coordinates;
 # multiply by positive scalar before each phase and physical pin derivative.
 Ln=D*(3887500-610500*KK+(1-KK**2)*(50225+5228*KK+734*KK**2+499*KK**3+321*KK**4))
 d=100000000*D*RX.denominator
 w=Ln*RX.numerator
 P1=d*P.diff(VV)-w*P
 P2=d*P1.diff(VV)-w*P1
 dpz=P.diff(UU)
 # Physical k derivative at constant z and phase, scaled by positive kr.
 dk=D*RZ.numerator*RX.numerator
 Pk=dk*P.diff(KK)-RZ.denominator*RX.numerator*Zn.diff(KK)*dpz-RX.denominator*RZ.numerator*Xn.diff(KK)*P.diff(VV)
 scale=S
 import numpy as np
 def sign(tag,A,sg,n,u=(-1,1),f=(-1,1)):
  bd=(tuple(map(s.Rational,u)),(-s.Rational(1),s.Rational(1)),tuple(map(s.Rational,f)))
  dd=tuple(A.degree(g) for g in RR.gens)
  M=np.zeros(tuple(d+1 for d in dd),dtype=object)
  for ex,c in A.items(): M[ex]=int(c)
  fac=scale*n
  for ax in sorted((0,1,2),key=lambda ax: bd[ax][0]!=bd[ax][1]):
   clo,chi=bd[ax]
   TT,k0=transf(dd[ax],clo,chi)
   if clo==chi:TT=TT[:1]
   M=np.moveaxis(np.tensordot(np.array(TT,dtype=object),M,axes=(1,ax)),0,ax)
   fac*=k0
  low=F(min(sg*i for i in M.flat),1)/fac
  print(tag,float(low),flush=True)
  assert low>eps
 sign('F_z',dpz,-1,RZ)
 sign('F_k',Pk,1,dk*kr)
 sign('left weighted phase derivative',P1,-1,100000000*D*RX.numerator,f=(-1,-1))
 sign('right weighted phase derivative',P1,1,100000000*D*RX.numerator,f=(1,1))
 sign('strict weighted curvature',P2,1,(100000000*D*RX.numerator)**2)
 sign('high ratio edge positive',P,1,1,u=(-1,-1))
 sign('low ratio sample negative',P,-1,1,u=(1,1),f=(0,0))
tube('.9935','.99615','.985510','.99105','-22.1413','-30.4471','.000004','.025','-.00004775','.97795',61,58,145,19000)


exec("from fractions import Fraction as Q\nq=Q\nclass I:\n def __init__(self,a,b=None): self.l=q(a);self.h=q(a if b is None else b)\n def __add__(self,b):\n  if not isinstance(b,I): b=I(b)\n  return I(self.l+b.l,self.h+b.h)\n __radd__=__add__\n def __neg__(self): return I(-self.h,-self.l)\n def __sub__(self,b): return self+-b if isinstance(b,I) else self+(-q(b))\n def __rsub__(self,b): return -self+b\n def __mul__(self,b):\n  if not isinstance(b,I): b=I(b)\n  a=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h]\n  return I(min(a),max(a))\n __rmul__=__mul__\n def __truediv__(self,b):\n  if not isinstance(b,I): b=I(b)\n  assert b.l>0\n  return self*I(1/b.h,1/b.l)\n def __rtruediv__(self,a): return I(a)/self\n def __pow__(self,n):\n  v=I(1)\n  for _ in range(n): v=v*self\n  return v\nfrom math import isqrt\nD=1<<100\ndef sqrt(a):\n assert a.l>0\n rt=lambda x:isqrt(x.numerator*D*D//x.denominator)\n return I(Q(rt(a.l),D),Q(rt(a.h)+1,D))\nQ=q; TT=I('.8288','.829'); kk=I('.95155','.953'); KT=I(0,'.5')\ndef calc(x,T=TT,k=kk):\n S=sqrt(1+x*x); Sx=x/S; Sxx=1/S**3\n D=S-T\n N=x*S+T*x*x\n s=N/D\n Nx=S+x*Sx+2*T*x; Nxx=2*Sx+x*Sxx+2*T\n sx=(Nx-s*Sx)/D\n sxx=(Nxx-2*sx*Sx-s*Sxx)/D\n sT=(x*x+s)/D\n A=1+T*x/S; B=1-T/S\n f=sqrt(A); m=sqrt(B)\n Ax=T/S**3; Bx=T*x/S**3\n Axx=-3*T*x/S**5;Bxx=T*(1-2*x*x)/S**5\n fx=Ax/(2*f); mx=Bx/(2*m)\n fxx=Axx/(2*f)-Ax*Ax/(4*f**3)\n mxx=Bxx/(2*m)-Bx*Bx/(4*m**3)\n fT=x/(2*S*f);mT=-1/(2*S*m)\n qF=(1-s-s*s)/2;qM=(s*s-s-1)/2\n qAp=(3-2*s)/2;qFp=(-1-2*s)/2;qMp=(-1+2*s)/2\n P=qAp+k*(f*qFp+m*qMp)\n dx=sx*P+k*(fx*qF+mx*qM)\n dxx=sx*sx*(-1-k*f+k*m)+sxx*P+2*k*sx*(fx*qFp+mx*qMp)+k*(fxx*qF+mxx*qM)\n dT=sT*P+KT*(f*qF+m*qM)+k*(fT*qF+mT*qM)\n return s,dx,dxx,dT,(-1+3*s-s*s)/2+k*(f*qF+m*qM)\n\ndef beta_ratio(r):\n C=(1+r*r)/(1-r*r); H=C*C\n er=(1+r)/(1-r)\n e=I(H)-sqrt(I(H*H-1))\n def j(m):\n  S=I(1); u=Q(1); M=Q(1)\n  for n in range(1,22):\n   u*=Q(2*n-3,2*n); M*=Q(2*n+1,2*n+4)\n   S=S+u*M*m**n\n  return I(S.l-m.h**22/(1-m.h),S.h)\n return sqrt(e*er)*j(I(1/er**2))/j(e*e)\ndef k_for(r):\n C=(1+r*r)/(1-r*r)\n return beta_ratio(r)*sqrt(I(C))\nu=Q('.041413'); x0=2*u/(1-u*u)\n\na=Q('.5315728300');b=Q('.5315728301')\nt=lambda r:2*r/(1+r*r)\nTR=I(t(a),t(b)); KR=I(k_for(a).l,k_for(b).h)\ndef TT0(r): return 2*r/(1+r*r)\ndef Tp(r): return 2*(1-r*r)/(1+r*r)**2\nrlo=Q('.5315');rhi=Q('.5316')\nassert TT.l<TT0(rlo)<TT0(rhi)<TT.h\nassert Q('.87')<Tp(rhi)<Tp(rlo)<Q('.873')\nu0=Q('.063');s0=Q('1.0019');u1=Q('.106');s1=Q('1.0057')\nassert s0*s0<1+u0*u0 and 1+u1*u1<s1*s1\nassert u0*(s0+TT.h*u0)/(s0-TT.h)<Q('.39')\nassert u1*(s1+TT.l*u1)/(s1-TT.l)>Q('.65')\nassert calc(I('.063','.106'))[2].h<-56\nassert calc(I('.080'))[1].l>Q('.19')\nassert calc(I('.086'))[1].h<-Q('.20')\ns,_,_,dt,_=calc(I('.080','.086'))\nassert Q('.39')<s.l<s.h<Q('.65')\nassert Q('.443')<dt.l<dt.h<Q('.900')\nassert Q('.443')*Q('.87')>Q('.38')\nfor t,direction in [('.08296838',1),('.08296840',-1)]:\n _,dp,_,_,_=calc(I(t),TR,KR)\n assert dp.l>0 if direction==1 else dp.h<0\nfor r,direction in [(a,-1),(b,1)]:\n _,dx,_,_,U=calc(I(x0),I(TT0(r)),k_for(r))\n if direction==-1:\n  assert U.h+max(abs(dx.l),abs(dx.h))**2/112 < -Q('2.97e-11')\n else:\n  assert U.l>Q('2.98e-11')\n\n\nrc=Q('.5315728300497771713742725752305')\nxc=Q('.0829683866793531694182430056569')\nss,dx,dxx,dt,U=calc(I(xc),I(TT0(rc)),k_for(rc))\nprint(\"center residuals\", [float(i) for i in (U.l,U.h,dx.l,dx.h)])\nassert max(abs(U.l),abs(U.h),abs(dx.l),abs(dx.h))<Q('2e-22')\nss,dx,dxx,dt,U=calc(I('.08296838','.08296840'),TR,KR)\nprint(\"Ux,Uxx broad\", [float(i) for i in (dx.l,dx.h,dxx.l,dxx.h)])\nassert max(abs(dx.l),abs(dx.h))<Q('.001')\nassert dxx.h<-68\n", globals())
tight_rc,tight_xc=rc,xc
from fractions import Fraction as F
from math import isqrt
D=1<<100
def cup(a,b): return -((-a)//b)
class I:
 def __init__(s,a,b=None):
  if isinstance(a,I):s.l,s.h=a.l,a.h;return
  aa,bb=F(a),F(a if b is None else b)
  s.l=aa.numerator*D//aa.denominator;s.h=cup(bb.numerator*D,bb.denominator)
 @staticmethod
 def raw(l,h):
  r=I(0);r.l,r.h=l,h;return r
 def __add__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);return I.raw(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I.raw(-s.h,-s.l)
 def __sub__(s,t):
  if isinstance(t,P):return NotImplemented
  return s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);a=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I.raw(min(a)//D,cup(max(a),D))
 __rmul__=__mul__
 def rec(s):
  assert s.l*s.h>0
  return I.raw(D*D//s.h,cup(D*D,s.l))
 def __truediv__(s,t):return s*I(t).rec()
 def __rtruediv__(s,t):return t*s.rec()
 def root(s):
  assert s.l>0
  a=isqrt(s.l*D);b=isqrt(s.h*D)
  return I.raw(a,b+(b*b<s.h*D))
 def __repr__(s):return str((s.l/D,s.h/D))
Z=(0,0,0); mx=(1,6,3)
class P:
 def __init__(s,v):s.a=v.a.copy() if isinstance(v,P) else (v if isinstance(v,dict) else {Z:I(v)})
 def __add__(s,v):
  v=P(v);w=s.a.copy()
  for j,b in v.a.items():w[j]=w.get(j,I(0))+b
  return P(w)
 __radd__=__add__
 def __neg__(s):return P({j:-b for j,b in s.a.items()})
 def __sub__(s,w):return s+-P(w)
 def __rsub__(s,w):return -s+w
 def __mul__(s,v):
  v=P(v);w={}
  for j,a in s.a.items():
   for k,b in v.a.items():
    z=tuple(j[i]+k[i] for i in range(3))
    if all(z[i]<=mx[i] for i in range(3)):w[z]=w.get(z,I(0))+a*b
  return P(w)
 __rmul__=__mul__
 def __pow__(s,n):
  p=P(1)
  for i in range(n):p=p*s
  return p
 def ser(s,q,C=None):
  a=s.a[Z];nz=P({i:b for i,b in s.a.items() if i!=Z});x=nz*a.rec()
  re=P(1);xn=P(1);b=F(1)
  for j in range(1,11):
   xn=xn*x;b*=F(q-j+1,j);re=re+b*xn
  return re*(C if C is not None else a.rec())
 def root(s):return s.ser(F(1,2),s.a[Z].root())
 def __truediv__(s,t):return s*P(t).ser(-1)
 def __rtruediv__(s,t):return P(t)*s.ser(-1)
 def jet(s,i,j):
  return P({(a,0,0):b for (a,x,v),b in s.a.items() if x==i and v==j})
def sincos(x,c,s):
 si=P(0);co=P(0)
 from math import factorial
 for i in range(8):
  if i%2:si=si+F((-1)**((i-1)//2),factorial(i))*x**i
  else:co=co+F((-1)**(i//2),factorial(i))*x**i
 return c*co-s*si,s*co+c*si

from math import factorial
j=P({(1,0,0):I(1)});x=P({(0,1,0):I(1)});v=P({(0,0,1):I(1)})
rr=I('.53157283004977716','.53157283004977719')
u=I('.08296838667935315','.08296838667935319'); cm=1/(1+u*u).root();sm=u*cm
rt=I(F(1,2)).root()
def beta(Y):
 z=Y-(Y*Y-1).root();m=z*z
 n=32;ans=P(1);cc=F(1);mm=F(1);power=P(1)
 for k in range(1,n+1):
  cc*=F(2*k-3,2*k);mm*=F(2*k+1,2*k+4);power=power*m
  ans=ans+cc*mm*power
 e=F(35,100)**(n+1)/(1-F(35,100))
 return (ans+P({Z:I(-e,e),(1,0,0):I(-1000*e,1000*e)}))/z.root()/16
def ca(a,b):return (a[0]+b[0],a[1]+b[1])
def cp(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cs(a,p):return (a[0]*p,a[1]*p)
def ccj(a):return (a[0],-a[1])
def geom(dr,de,dg,da,needA):
 for a in (dr+de,dr-de):
  a=I(a);assert max(abs(a.l),abs(a.h))<3*D
 ra=P(rr)+j*(dr+de);rb=P(rr)+j*(dr-de)
 th=x+j*da; ga=j*dg
 srt=[sincos(th-ga,cm,sm),sincos(th+ga,-sm,cm)]
 cg,sg=sincos(ga,rt,rt)
 c2=cg*cg-sg*sg;s2=2*cg*sg
 cT,sT=sincos(th,(cm-sm)*rt,(cm+sm)*rt)
 C=[(1+r*r)/(1-r*r) for r in (ra,rb)]
 S=[2*r/(1-r*r) for r in (ra,rb)]
 T=[s/c for s,c in zip(S,C)]
 CH=C[0]*C[1]-S[0]*S[1]*c2
 # Marker Cauchy disk |j|=.001: radii vary <.003, |r|<.535,
 # |C_i-C_*|<.015, |S_i-S_*|<.02, |cos(2 gamma)|<.003.
 # In particular Re C_i and Re CH >1.7, then |e^(-2 length)|<.35.
 assert F('1.78')<(1+F('.5315728300')**2)/(1-F('.5315728300')**2)
 assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)+F('.015')<F('1.82')
 assert 2*F('.5315728301')/(1-F('.5315728301')**2)+F('.018')<F('1.6')
 assert F('.002')/(1-F('.002')**2)<F('.003')
 for ak,bk in ((F('.5315728301')+F('.003'),F('.535')),
               (4*F('.535')/(1-F('.535')**2)**2,F(5)),
               (2*(1+F('.535')**2)/(1-F('.535')**2)**2,F('6')),
               (F('.015'),F('1.78')-F('1.7')),
               (2*F('1.82')*F('.015')+(F('1.6')**2)*F('.003'),F('1.78')**2-F('1.7')),
               (1/F('1.7')**2,F('.35'))):
  assert ak<bk
 W=[beta(C[1-i])/beta(CH)*C[i].root() for i in range(2)]
 LL=[P(0)]; WW=[P(1)]; PP=[]
 for (co,si),ti,ri,wi in zip(srt,T,(ra,rb),W):
  den=1-ti*co; h=(1+ti*co)/den; B=ti*si/den
  bs=2*B/(1+h*v)
  L=bs+v*bs**3/3+v*v*bs**5/5+v**3*bs**7/7
  LL.append(L);WW.append(wi*(1-v*bs*bs).ser(F(1,4),I(1))*((den+(1+ti*co)*v)/(1+v)).root())
  P0=1+ri*ri-2*ri*co*(1-v)/(1+v)
  PP.append(P0*P0-16*ri*ri*si*si*v/(1+v)**2)
 U=P(0)
 for i in range(3):
  a,b=(i+1)%3,(i+2)%3
  XX=LL[i]-(LL[a]+LL[b])/2; YY=LL[a]-LL[b]
  sc=P(0)
  for n in range(1,5):
   q=sum((XX**(2*k)*YY**(2*(n-k))*F(1,factorial(2*k)*factorial(2*(n-k)))) for k in range(n+1))
   q=q-(F(3,2)*YY)**(2*n)*F(1,factorial(2*n))
   sc=sc+v**(n-1)*q
  U=U+WW[i]*sc
 U=U/LL[2]**2
 if not needA:return U,None
 q=ra*rb
 d=1-2*q*c2+q*q
 ar=(q*c2-q*q)/d;ai=q*s2/d
 ee=[(P(1),P(0)),(cg,sg),(c2,s2)];Fnn=[]
 for n in range(3):
  val=(P(0),P(0))
  for k in range(n+1):
   z=n-2*k;ei=ee[z] if z>=0 else ccj(ee[-z])
   val=ca(val,cs(ei,ra**k*rb**(n-k)))
  z=cp(ee[n],(ar,ai))
  val=ca(val,ca(cs(z,rb**n),cs(ccj(z),ra**n)))
  Fnn.append(cs(val,1/((1-ra*ra)*(1-rb*rb))))
 z=(1-v)/(1+v)
 K=Fnn[0][0]*(1+2*z*z)/8-cp(Fnn[1],(cT,sT))[0]*z/2+cp(Fnn[2],(cT*cT-sT*sT,2*cT*sT))[0]/8
 A=K*LL[2]**2/((1+v)**4*PP[0]**1*PP[1]**1*(PP[0]*PP[1]).root().root())
 return U,A
def only(p,k):
 return p.a.get((k,0,0),I(0))

rr_tight,cm_tight,sm_tight=rr,cm,sm
rr=I('.5315728300','.5315728301')
u=I('.08296838','.08296840'); cm=1/(1+u*u).root();sm=u*cm
Rb=geom(I(1),I(0),I(0),I(0),False)[0]
Ur_b=only(Rb.jet(0,0),1);Uxrr=only(Rb.jet(1,0),1)
print("BROAD",Ur_b,Uxrr)
assert F(Ur_b.l,D)>F('.59')
assert max(abs(F(Uxrr.l,D)),abs(F(Uxrr.h,D)))<10000
# U_xr=U_theta,r/(1+x^2), so the same bound holds in the x=tangent chart.
re=F('2e-22')*(1+F('.001')/68)/(F('.59')-F('.001')*10000/68)
xe=(F('2e-22')+10000*re)/68
assert re<F('5e-22') and xe<F('8e-20')
assert F('.53157283004977716')< tight_rc-re<tight_rc+re<F('.53157283004977719')
assert F('.08296838667935315')< tight_xc-xe<tight_xc+xe<F('.08296838667935319')
rr,cm,sm=rr_tight,cm_tight,sm_tight

R=geom(I(1),I(0),I(0),I(0),False)[0];Ur=only(R.jet(0,0),1);Uxr=only(R.jet(1,0),1)
print("Ur",Ur)
def recenter(p,shift):
 xp=[(x+shift)**i for i in range(7)]
 return sum(xp[k]*P({(a,0,b):c}) for (a,k,b),c in p.a.items())
def evalray(de,dg):
 pure=geom(I(0),I(de),I(dg),I(0),False)[0]
 dr=-only(pure.jet(0,0),1)/Ur
 # Dependency-safe tighter gamma slopes from certified previous runs.
 
 dangle=-(only(pure.jet(1,0),1)+Uxr*dr)/(2*only(pure.jet(2,0),0))
 
 print("ray",de,dg,"dr",dr,"angle",dangle)
 U,A=geom(dr,I(de),I(dg),dangle,True)
 th1=-U.jet(1,1)/(2*U.jet(2,0))
 th2=-(2*U.jet(1,2)+4*U.jet(2,1)*th1+6*U.jet(3,0)*th1**2)/(2*U.jet(2,0))
 # Moving angular maximum to second boost order suffices for M_3 (stationarity).
 U=recenter(U,th1*v+th2*v*v/2);A=recenter(A,th1*v+th2*v*v/2)
 def segment(p,k):return P({(a,0,b):c for (a,i,b),c in p.a.items() if i==k})
 d=-sum(segment(U,k)*x**(k-2) for k in range(2,7))
 d0=segment(d,0);z0=d0.a[Z]
 B=[]
 for n in range(3):
  q=F(-2*n-1,2); C=d.ser(q,I(1))
  # Constant d^q in binomial expansion; exact d coefficient hinges on this.
  fac=(P(z0)**n*P(z0).root()).ser(-1)
  B.append(segment(A*C*fac,2*n))
 B0,B2,B4=B
 def J(p,k):
  return p.jet(0,k)
 M1=J(U,1);M2=2*J(U,2);M3=6*J(U,3)
 q=B2/(5*B0)
 b0=J(B0,0);b01=J(B0,1)
 k1=b01/b0+J(q,0)*M1+3*M2/(4*M1)
 k2=2*J(B0,2)/b0-(b01/b0)**2+2*J(q,1)*M1+J(q,0)*M2+(6*J(B4,0)/(35*b0)-J(q,0)**2)*M1**2+M3/(2*M1)-3*M2**2/(8*M1*M1)
 print("K1,K2",k1.a,k2.a)
 return only(k1,1),only(k2,1)
e1,e2=evalray(1,0);g1,g2=evalray(0,1)
J=e1*g2-g1*e2
print("raw determinant",J)

assert F(6256)<F(J.l,D)<F(J.h,D)<F(6257)
print("PASS exact full raw upper-exclusive local physical Jacobian")

import sympy as s
from sympy.polys.rings import ring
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
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)


assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0
from fractions import Fraction as F
from math import comb
from itertools import product
u,v,w=s.symbols("u v w")
def bernbox(blo,bhi,tlo,thi,dforce=None):
 poly=s.Poly(Z.as_expr().subs({x:u,t:s.Rational(tlo)+s.Rational(thi-tlo)*v,bs:s.Rational(blo)+s.Rational(bhi-blo)*w}),u,v,w)
 deg=poly.degree_list()
 a={i:F(z) for i,z in poly.terms()}
 for k,d in enumerate(deg):
  new={}
  for i in product(*[range(g+1) for g in deg]):
   new[i]=sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(d,j)) for j in range(i[k]+1))
  a=new
 return a,deg
def split(a,deg,axis):
 l,r={},{};d=deg[axis]
 for ints in product(*[(range(g+1) if k!=axis else [0]) for k,g in enumerate(deg)]):
  ix=lambda j:ints[:axis]+(j,)+ints[axis+1:]
  L=[a[ix(j)] for j in range(d+1)]
  l[ix(0)]=L[0];r[ix(d)]=L[-1]
  for k in range(1,d+1):
   L=[(uu+vv)/2 for uu,vv in zip(L,L[1:])]
   l[ix(k)]=L[0];r[ix(d-k)]=L[-1]
 return l,r
def cert(blo,bhi,tlo,thi,dep=12):
 a,g=bernbox(blo,bhi,tlo,thi);S=[(a,0)];nd=0;bound=0
 while S:
  a,k=S.pop()
  if min(a.values())>=0:nd+=1;bound=max(k,bound);continue
  if k==dep:return False,k,nd
  ls=split(a,g,k%3);S.extend((x,k+1) for x in ls)
 return True,bound,nd

def polybox(expr,xlo,xhi,blo,bhi,tlo,thi,dforce=None):
 poly=s.Poly(expr.subs({x:s.Rational(xlo)+s.Rational(xhi-xlo)*u,t:s.Rational(tlo)+s.Rational(thi-tlo)*v,bs:s.Rational(blo)+s.Rational(bhi-blo)*w}),u,v,w)
 deg=dforce or tuple(max(k,0) for k in poly.degree_list())
 a={i:F(z) for i,z in poly.terms()}
 for k,d in enumerate(deg):
  a={i:sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(d,j)) for j in range(i[k]+1)) for i in product(*[range(g+1) for g in deg])}
 return a,deg
def xranges(expr,lo,hi,dep):
 a,g=polybox(expr,lo,hi,BL,BH,TL,TH)
 S=[a]
 for _ in range(dep):S=[v for a in S for v in split(a,g,0)]
 return [(lo+(hi-lo)*F(k,len(S)),lo+(hi-lo)*F(k+1,len(S)),min(a.values()),max(a.values())) for k,a in enumerate(S)]
def ratrange(N,D,lo,hi,dep):
 # A common Bernstein degree yields a convex average of coefficient ratios.
 N=s.Poly(N,x,t,bs).as_expr(); D=s.Poly(D,x,t,bs).as_expr()
 da=[max(i,j) for i,j in zip(s.Poly(N,x,t,bs).degree_list(),s.Poly(D,x,t,bs).degree_list())]
 a,g=polybox(N,lo,hi,BL,BH,TL,TH,da); b,_=polybox(D,lo,hi,BL,BH,TL,TH,da)
 S=[(a,b)]
 for _ in range(dep):S=[(m,n) for a,b in S for m,n in zip(split(a,g,0),split(b,g,0))]
 for k,(a,b) in enumerate(S):
  assert min(b.values())>0
  values=[a[i]/b[i] for i in a]
  yield lo+(hi-lo)*F(k,len(S)),lo+(hi-lo)*F(k+1,len(S)),min(values),max(values)
from math import isqrt
DEN=10**15
def sq(x):
 m=isqrt(x.numerator*DEN**2//x.denominator)
 return F(m,DEN),F(m+1,DEN)
def out(x):return (F(x*DEN//1,DEN),F(-(-x*DEN//1),DEN))


# Floating estimates propose anchors only. Accepted chart conclusions are exact.
import numpy as np
from itertools import product
ZC=s.lambdify((bs,t),s.Poly(num,x).all_coeffs(),'numpy')
Ar=s.fraction(A);Br=s.fraction(B)
def xmin(expr,U,V,dep=4):
 a,g=polybox(expr,U,V,BL,BH,TL,TH)
 Q=[a]
 for _ in range(dep):
  if min(min(r.values()) for r in Q)>0:break
  Q=[p for a0 in Q for p in split(a0,g,0)]
 return min(min(r.values()) for r in Q)
def lx(x):
 return 1+(BH+1)*TL*(1-x)/(BH-TL),1+(BL+1)*TH*(1-x)/(BL-TH)
def anchor(U,Vmax):
 if xmin(Z.as_expr(),F(0),U)<=0 or xmin(Z.as_expr(),Vmax,F(1))<=0:return None
 integ=F(0)
 for lo,hi,_,Ahi in ratrange(*Ar,U,1,6):
  al=sq(lo*lx(hi)[0])[0];ah=sq(hi*lx(lo)[1])[1]
  ihi=Ahi/(al if Ahi>=0 else ah)
  zlo,zhi=sq(1-hi),sq(1-lo)
  width=(zhi[0]-zlo[1],zhi[1]-zlo[0])
  integ+=out(2*ihi*width[ihi>=0])[1]
 Bhi=next(ratrange(*Br,U,U,0))[3]
 if Bhi>=0:return None
 rho=integ+Bhi/sq(U*(1-U)*lx(U)[1])[1]
 rise=F(0)
 for lo,hi,zlo,_ in xranges(Z.as_expr(),U,Vmax,5):
  ylo=sq(lo*(1-hi)*lx(hi)[0])[0]
  Mlo=min(BL+q*(BL-(BL+1)*hi) for q in (TL,TH))
  dl=96*(BL-1)*(1-hi)**3*Mlo**2*ylo
  rise+=out((hi-lo)*max(0,-zlo)/dl)[1]
 return rho+rise
def propose():
 lo=[];hi=[]
 for b0,t0 in product([BL,(BL+BH)/2,BH],[TL,(TL+TH)/2,TH]):
  roots=sorted(q.real for q in np.roots(ZC(float(b0),float(t0))) if abs(q.imag)<1e-8 and 0<q.real<1)
  if len(roots)>=2:lo.append(roots[0]);hi.append(roots[-1])
 if not lo:return F(2,5),F(7,10)
 return F(max(1,int(min(lo)*200)-3),200),F(min(199,int(max(hi)*200)+4),200)

def signed_A_integral_upper(lo,hi,Ahi):
 al=sq(lo*lx(hi)[0])[0];ah=sq(hi*lx(lo)[1])[1]
 ai=Ahi/(al if Ahi>=0 else ah)
 zlo,zhi=sq(1-hi),sq(1-lo)
 # Bound signed integral using x=1-v^2, retaining negative signs.
 width=(zhi[0]-zlo[1],zhi[1]-zlo[0])
 return out(2*ai*width[ai>=0])[1]
def direct_negative(U,V,dep=6):
 if xmin(Z.as_expr(),F(0),U)<=0 or xmin(Z.as_expr(),V,F(1))<=0:return None
 total=sum((signed_A_integral_upper(l,h,v) for l,h,_,v in ratrange(*Ar,V,1,7)),start=F(0))
 LA=list(ratrange(*Ar,U,V,dep))
 LB=list(ratrange(*Br,U,V,dep))
 largest=None
 for (l,h,_,av),(lb,hb,_,bv) in zip(LA[::-1],LB[::-1]):
  assert l==lb and h==hb
  Ai=signed_A_integral_upper(l,h,av)
  dlo=sq(l*(1-h)*lx(h)[0])[0];dhi=sq(h*(1-l)*lx(l)[1])[1]
  Bs=bv/(dlo if bv>=0 else dhi)
  bound=total+max(F(0),Ai)+Bs
  largest=bound if largest is None else max(largest,bound)
  total+=Ai
 return largest

Toperator=lambda f:s.factor(P*s.diff(f,x)+s.diff(P,x)*f/2)
R0=A;U0=s.S(0)
xr=s.factor(s.solve(L,x)[0])
for v0 in (0,xr):
 v=1/(x-v0)
 num0=s.cancel((x-v0)*R0).subs(x,v0)
 den0=s.cancel((x-v0)*Toperator(v)).subs(x,v0)
 coeff=s.cancel(num0/den0)
 U0=s.cancel(U0+coeff*v)
 R0=s.cancel(R0-coeff*Toperator(v))
R0=s.Poly(R0,x)
for j in range(R0.degree(),1,-1):
 v=x**(j-2); g0=s.Poly(Toperator(v),x)
 coeff=s.cancel(R0.nth(j)/g0.nth(j))
 U0=s.cancel(U0+coeff*v)
 R0=s.Poly(s.cancel((R0-coeff*g0).as_expr()),x)
W0,W1=[s.factor(R0.nth(j)) for j in range(2)]
H=s.factor(B-P*U0)
assert s.cancel(A-W0-W1*x-Toperator(U0))==0
print('exact incomplete elliptic two-master rho reduction checked',flush=True)
def positive_den(expr):
 n,d=s.fraction(expr)
 if d.subs({bs:s.Rational(7,5),t:s.Rational(1,2),x:s.Rational(1,2)})<0:n,d=-n,-d
 return n,d
Wr=[positive_den(W0),positive_den(W1)];Hr=positive_den(H)
from functools import lru_cache
@lru_cache(None)
def incomplete(c,u):
 # All coefficients and product integrals here are exact rationals.
 N=64;W=1-u;norm=1+c*W/2;q=c*W/norm;rr=q/2
 aa=[F(comb(2*j,j),4**j)*W**j for j in range(N+1)]
 bb=[F(0)]*(N+1)
 for j in range(N+1):
  z=F((-1)**j*comb(2*j,j),4**j)*q**j
  for i in range(j+1):bb[i]+=z*comb(j,i)*F(-1,2)**(j-i)
 prod=[sum(aa[i]*bb[j-i] for i in range(max(0,j-N),min(N,j)+1)) for j in range(2*N+1)]
 ip0=sum(z/F(2*j+1) for j,z in enumerate(prod))
 ip1=ip0-W*sum(z/F(2*j+3) for j,z in enumerate(prod))
 e1=W**(N+1)/(1-W);e2=rr**(N+1)/(1-rr)
 er=e1/(1-rr)+e2/(1-W)
 lo,hi=sq(W/norm)
 return [(2*lo*max(0,j-er),2*hi*(j+er)) for j in (ip0,ip1)]
def mult(a,b):
 vals=[x*y for x in a for y in b]
 return min(vals),max(vals)


# Fixed q converts the three density masters into pin-independent constants.
from math import comb
z0=s.symbols('z0')
q0=F(162,215);c0=q0/(1-q0)
t0=s.Rational(q0)/(1+z0-s.Rational(q0))
subs={bs:1/z0,t:t0}
def tend(expr):return s.cancel(expr.subs(subs))
def zmom_bounds(q):
 a=F(1);d=m=F(0)
 for j in range(150):
  d+=a;m+=a*F(2*j+1,2*j+2);a*=q*F(2*j+1,2*j+2)**2
 tail=a/(1-q)
 return m/(d+tail),(m+tail)/d
def z_transform(P,lo,hi,n):
 dd=s.Poly(P,z0);ret=[]
 for r in range(n+1):
  v=F(0)
  for (k,),a in dd.terms():
   for j in range(min(r,k)+1):
    v+=F(a)*comb(k,j)*lo**(k-j)*(hi-lo)**j*F(comb(r,j),comb(n,j))
  ret.append(v)
 return ret
def zlinear(expressions,intervals,lo,hi):
 rr=[s.fraction(s.cancel(x)) for x in expressions]
 D=s.lcm([x[1] for x in rr]);A=[s.cancel(x*D) for x in expressions]
 if D.subs(z0,s.Rational(4,5))<0:D=-D;A=[-x for x in A]
 n=max(int(s.degree(f,z0)) for f in [D]+A if f)
 db=z_transform(D,lo,hi,n);assert min(db)>0
 ass=[z_transform(f,lo,hi,n) for f in A]
 low=[];high=[]
 for j in range(n+1):
  w=[sorted((a[j]*l,a[j]*h)) for a,(l,h) in zip(ass,intervals)]
  low.append(sum(x[0] for x in w)/db[j]);high.append(sum(x[1] for x in w)/db[j])
 return min(low),max(high)
A0=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
B0=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
def rho_z(u,lo,hi):
 I0,I1=incomplete(c0,u);yl,yh=sq(u*(1-u)*(1+c0*(1-u)))
 return zlinear([tend(W0),tend(W1),tend(H.subs(x,s.Rational(u)))],[I0,I1,(1/yh,1/yl)],lo,hi)


lo,hi=F(161,200),F(203,250)
raw_incomplete=incomplete
def atan_bounds(x):
 n=80; p=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
 return p,p+x**(2*n+1)/(2*n+1)
al,ah=atan_bounds(F(1,5));bl,bh=atan_bounds(F(1,239))
pil,pih=16*al-4*bh,16*ah-4*bl
@lru_cache(None)
def incomplete(c,u):
 if u>F(1,5):return raw_incomplete(c,u)
 q=c/(1+c)
 a=F(1);K=M=F(0)
 for j in range(180):
  K+=a;M+=a*F(2*j+1,2*j+2);a*=q*F(2*j+1,2*j+2)**2
 e=a/(1-q)
 zl,zh=sq(1-q)
 integral=[mult((pil*zl,pih*zh),(K,K+e)),mult((pil*zl,pih*zh),(M,M+e))]
 N=26
 cfs=[F(comb(2*j,j),4**j) for j in range(N+1)]
 coeff=[sum(cfs[j]*cfs[k-j]*q**(k-j) for j in range(k+1))*u**k for k in range(N+1)]
 tail=u**(N+1)*(F(N+2)/(1-u)+u/(1-u)**2)
 sl,sh=sq(u*(1-q))
 for xj in (0,1):
  v=sum(f/F(2*(k+xj)+1) for k,f in enumerate(coeff))
  cl,ch=2*sl*u**xj*v,2*sh*u**xj*(v+tail)
  integral[xj]=(integral[xj][0]-ch,integral[xj][1]-cl)
 return integral
rho0,rho1,rho2=(rho_z(xm,lo,hi) for xm in (F(1,25),F(1,3),F(4,5)))
print('early, middle, late density markers',list(map(float,rho0)),list(map(float,rho1)),list(map(float,rho2)),flush=True)
assert rho0[1]<0 and rho1[1]<0 and rho2[0]>0
Dnear=s.cancel(tend(P*s.diff(B,x)-s.diff(P,x)*B/2-P*A)/x)
assert not Dnear.subs(x,0).has(s.zoo)
leftslope=zlinear([Dnear.subs(x,0)],[(F(1),F(1))],lo,hi)
assert leftslope[1]<0
print('strict initial negative density slope numerator',list(map(float,leftslope)),flush=True)
BL,BH=lo,hi;TL=TH=F(0)
def rangex(expr,l,h):
 N,D=s.fraction(s.factor(s.cancel(tend(expr).subs(z0,bs))))
 if D.subs({bs:s.Rational(4,5),x:s.Rational(1,2)})<0:N,D=-N,-D
 return next(ratrange(N,D,l,h,0))[2:]
W0box=rangex(W0,0,1);W1box=rangex(W1,0,1)
def density_upper(l,h):
 L,U=incomplete(c0,h),incomplete(c0,l)
 Yl=sq(l*(1-h)*(1+c0*(1-h)))[0]
 Yh=sq(h*(1-l)*(1+c0*(1-l)))[1]
 es=[s.cancel(tend(e)).subs(z0,bs) for e in (W0,W1,H)]
 D=s.lcm([s.fraction(e)[1] for e in es]); A1=[s.cancel(e*D) for e in es]
 if D.subs({bs:s.Rational(4,5),x:s.Rational(1,2)})<0:D=-D;A1=[-e for e in A1]
 terms=[D]+A1
 deg=[max(int(s.Poly(e,x,t,bs).degree_list()[j]) for e in terms if e) for j in range(3)]
 B1=[polybox(e,l,h,lo,hi,F(0),F(0),deg)[0] for e in terms]
 assert min(B1[0].values())>0
 master=[(L[0][0],U[0][1]),(L[1][0],U[1][1]),(1/Yh,1/Yl)]
 return max(sum(max(B1[j+1][i]*v for v in ee) for j,ee in enumerate(master))/den for i,den in B1[0].items())
uu=max(density_upper(F(i,400),F(i+1,400)) for i in range(40,60))
assert uu < -F(1,100)
print('uniform negative density slab [.1,.15], upper bound',float(uu),flush=True)
def abs_bound(expr):
 N,D=s.fraction(s.factor(s.cancel(tend(expr).subs(z0,bs))))
 if D.subs({bs:s.Rational(4,5),x:s.Rational(1,2)})<0:N,D=-N,-D
 return max(max(abs(l),abs(h)) for _,_,l,h in ratrange(N,D,F(0),F(1),4))
mass=96*(1-lo)*hi**2*(1+hi)**5*(abs_bound(x*A)+abs_bound((1-x)**2*B))
assert mass<10000
#  S*kappa/pi > 1/10 using sqrt(1-q)>2/5 and pi<4.
assert 1-q0>F(4,25)
assert 96*(1-hi)*lo**2*(1+lo-q0)**3*(1+lo)**2*F(1,10)>F(1,10)
m=F(1,10)*F(1,100)*F(17,20)**2*F(3,50)*F(1,20)
assert m>F(1,1000000)
assert F(1,1000000)*F(17,20)**118>10000*F(2,3)**118
print('uniform high-moment gain all n>=120 and total variation',float(m),float(mass),flush=True)

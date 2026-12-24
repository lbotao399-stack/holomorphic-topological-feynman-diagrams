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
from itertools import product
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

def weighted_upper(w0,w1,cm,cM,u):
 if u==1:return F(0)
 cut=-w0/w1 if w1 else F(0)
 pts=[u,1] if not u<cut<1 else [u,cut,F(1)]
 total=F(0)
 for lo,hi in zip(pts,pts[1:]):
  c=cm if w0+w1*(lo+hi)/2>=0 else cM
  Ilo=incomplete(c,lo);Ihi=incomplete(c,hi)
  for j,w in enumerate((w0,w1)):
   total+=mult((w,w),(Ilo[j][0]-Ihi[j][1],Ilo[j][1]-Ihi[j][0]))[1]
 return total
def direct_weighted(U,V,dep=4):
 if xmin(Z.as_expr(),F(0),U)<=0 or xmin(Z.as_expr(),V,F(1))<=0:return None
 cm=(BH+1)*TL/(BH-TL);cM=(BL+1)*TH/(BL-TH)
 w0,w1=(next(ratrange(*v,U,U,0))[3] for v in Wr)
 def check(l,h,Hlo,Hhi):
  vals=[l,h]
  if w1:
   t0=-w0/w1
   if l<t0<h:vals.append(t0)
  ell=max(weighted_upper(w0,w1,cm,cM,v) for v in vals)
  yl=sq(l*(1-h)*lx(h)[0])[0];yh=sq(h*(1-l)*lx(l)[1])[1]
  return mult((Hlo,Hhi),(1/yh,1/yl))[1]+ell
 pts=[(u,u,*next(ratrange(*Hr,u,u,0))[2:]) for u in (U,V)]
 for h,z0 in zip(ratrange(*Hr,U,V,dep),xranges(Z.as_expr(),U,V,dep)):
  assert h[0:2]==z0[0:2]
  if z0[2]<=0<=z0[3]:pts.append(h)
 return max(check(*q) for q in pts)


anchors={(140,16):(F('83/200'),F('17/25')),
(140,17):(F('17/40'),F('67/100')),
(140,18):(F('87/200'),F('33/50')),
(140,19):(F('9/20'),F('13/20')),
(140,20):(F('47/100'),F('127/200')),
(141,16):(F('43/100'),F('33/50')),
(141,17):(F('89/200'),F('13/20')),
(141,18):(F('23/50'),F('16/25')),
(141,19):(F('12/25'),F('31/50')),
(142,16):(F('91/200'),F('16/25')),
(142,17):(F('47/100'),F('5/8'))}
for i,j in product(range(140,144),range(16,24)):
 BL,BH,TL,TH=F(i,100),F(i+1,100),F(j,40),F(j+1,40)
 if (i,j) not in anchors:
  assert xmin(Z.as_expr(),F(0),F(1))>=0
  continue
 U,V=anchors[i,j];m=direct_weighted(U,V,5)
 assert m is not None and m<0
 print(i,j,float(m),flush=True)
print('fixed exact 32-box density bridge on 2/5<=t<=3/5',flush=True)

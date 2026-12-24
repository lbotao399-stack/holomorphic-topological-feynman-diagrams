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
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
ROUND=10**24
def iv(a):return a if isinstance(a,tuple) else (F(a),F(a))
def rnd(a):return F(a[0]*ROUND//1,ROUND),F(-(-a[1]*ROUND//1),ROUND)
def add(a,b):
 a,b=iv(a),iv(b);return rnd((a[0]+b[0],a[1]+b[1]))
def mul(a,b):
 v=[i*j for i in iv(a) for j in iv(b)];return rnd((min(v),max(v)))
def neg(a): a=iv(a);return -a[1],-a[0]
def div(a,b):
 b=iv(b)
 if b[1]<0:return div(neg(a),neg(b))
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))

def sub(a,b):return add(a,neg(b))
def pw(a,n):
 w=iv(1)
 for _ in range(n):w=mul(w,a)
 return w
from functools import lru_cache
from itertools import product
ts=[(i,j,k) for i in range(5) for j in range(5-i) for k in range(5-i-j) if i+j+k<=4]
mu=[F(comb(2*i,i),4**i) for i in range(200)]
@lru_cache(None)
def coeff(j0,ib,it):
 p=ps[j0]
 ans={(0,k):Qs[j0].nth(k) for k in range(Qs[j0].degree()+1)}
 for v in [bs]*ib+[t]*it:
  nxt={}
  for (m,k),e in ans.items():
   nxt[m,k]=nxt.get((m,k),0)+s.diff(e,v)
   nxt[m+1,k+1]=nxt.get((m+1,k+1),0)+(p+m-s.Rational(1,2))*s.diff(q,v)*e
  ans={key:s.factor(e) for key,e in nxt.items()}
 return ans
@lru_cache(None)
def prep(e):
 a,b=s.fraction(s.factor(e))
 def pol(e):
  q=s.Poly(e,t)
  return tuple(tuple(F(u) for u in s.Poly(c,bs).all_coeffs()) for c in q.all_coeffs())
 return pol(a),pol(b)
def evals(bb,tt,zz,wanted):
 @lru_cache(None)
 def pol(cs):
  y=iv(0)
  for cc in cs:
   w=iv(0)
   for c in cc:w=add(mul(w,bb),c)
   y=add(mul(y,tt),w)
  return y
 def rat(e):
  a,b=prep(e)
  return div(pol(a),pol(b))
 Q=rat(q);assert Q[1]<F(51,100)
 E=[iv(1)]
 for n in range(1,67):E.append(div(mul(E[-1],zz),n))
 err=4*max(map(abs,E[-1]));E=E[:-1]
 @lru_cache(None)
 def W(p):
  ans=[iv(1)]
  for n in range(74):ans.append(mul(ans[-1],mul(Q,(F(p)-F(1,2)+n)/(n+1))))
  rem=4*max(map(abs,ans[-1]))
  return [add((-rem,rem),sumiv([mul(a,mu[k+n]) for n,a in enumerate(ans[:-1])])) for k in range(90)]
 @lru_cache(None)
 def integ(p,j,k):
  return add((-err,err),sumiv([div(mul(en,W(p)[k+n]),n+j+1) for n,en in enumerate(E)]))
 @lru_cache(None)
 def phase(p,j,k,dz):
  return sumiv([mul(comb(dz,l)*F(factorial(j),factorial(j-l)),mul(pw(zz,j-l),integ(p,j+dz-l,k+dz-l))) for l in range(min(j,dz)+1)])
 out={}
 for ib,it,iz in wanted:
  ans=iv(0)
  for j,p in enumerate(ps):
   for (m,k),ck in coeff(j,ib,it).items():
    ans=add(ans,mul(rat(ck),phase(p+m,j,k,iz)))
  out[ib,it,iz]=ans
 return out
def sumiv(seq):
 o=iv(0)
 for v in seq:o=add(o,v)
 return o
b0=F(7,5);t0=F('0.40823574');z0=F('-5.20996899')
P0=((38,0),(-655,3781))
I0=(0,0,0); eb=(1,0,0);et=(0,1,0);ez=(0,0,1)
ind=lambda *a:tuple(sum(z) for z in zip(*a))

def box(x,r):return(x-r,x+r)
def mag(v):return max(map(abs,v))
def lin(i,u):return sumiv(mul(P0[i][k],u[k]) for k in range(2))
a=F(-1153,500);c=F(1141,200)
rb=F(1,10000);rx=F(1,100000)
rad=[rb,abs(a)*rb+rx,abs(c)*rb+rx]
units=[eb,et,ez]
dire=[1,a,c]
D=evals(box(b0,rad[0]),box(t0,rad[1]),box(z0,rad[2]),[z for z in ts if sum(z)==4 and z[2]>=1 or sum(z)==3])
print("D success",flush=True)
M=evals(iv(b0),iv(t0),iv(z0),[z for z in ts if sum(z)<=3])
print("M success",flush=True)
def pe(i,ds,e):return lin(i,[ds[e],ds[ind(e,ez)]])
def combi(i,ds,e,d):return sumiv(mul(v,pe(i,ds,ind(e,x))) for v,x in zip(d,units) if v)
for i in range(2):
 re=mag(pe(i,M,I0))+rb*mag(combi(i,M,I0,dire))
 q2=sumiv(mul(dire[k]*dire[l],pe(i,M,ind(units[k],units[l]))) for k,l in product(range(3),repeat=2))
 re+=rb**2/2*mag(q2)
 q3=sum(abs(dire[k]*dire[l]*dire[m])*mag(pe(i,D,ind(units[k],units[l],units[m]))) for k,l,m in product(range(3),repeat=3))
 re+=rb**3/6*q3
 row=0
 for j,e in enumerate([et,ez]):
  cv=mag(sub(int(i==j),pe(i,M,e)))
  cv+=rb*mag(combi(i,M,e,dire))
  cv+=rx*sum(mag(pe(i,M,ind(e,u))) for u in [et,ez])
  cv+=sum(rad[k]*rad[l]*mag(pe(i,D,ind(e,units[k],units[l]))) for k,l in product(range(3),repeat=2))/2
  row+=cv
 print(i,'center',float(re/rx),'row',float(row),flush=True)
 assert re/rx+row<1
for e,lower in [(et,F(1,50)),(ind(ez,ez),F(1,5000))]:
 err=sum(r*mag(M[ind(e,u)]) for r,u in zip(rad,units))
 err+=sum(rad[k]*rad[l]*mag(D[ind(e,units[k],units[l])]) for k,l in product(range(3),repeat=2))/2
 print('derivative lower',float(M[e][0]-err))
 assert M[e][0]-err>lower

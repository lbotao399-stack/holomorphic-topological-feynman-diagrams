from fractions import Fraction as F
from math import factorial,comb,prod
from functools import lru_cache
from time import monotonic
import sys
import gutil,halfq
def pref_shift(a,b,q):
 m=len(a)
 G=halfq.gamma(q);r=F(2)**(m-1)/G[0]**m;p=-m*G[1]
 for x in a+b:
  g,k=halfq.gamma(q-x);r*=g;p+=k
 return r,p
def mode_num(a,b,q,n):
 q=F(q);a=tuple(map(F,a));b=tuple(map(F,b))
 mm=len(a);lam=q-1
 j=next((i for i,t in enumerate(a) if t.denominator==2),0)
 a=a[j:]+a[:j];b=b[j:]+b[:j]
 beta=[q-x for x in b]
 x=n+lam
 def rf(y,r):return prod(y+i for i in range(r))
 opts=[]
 for e in range(mm):
  k=int(b[e])-1
  A=x*rf(lam-k,k+1)/lam
  opts.append({2*j:A*(-1)**j*comb(k,j)/rf(x+j-k,k+1) for j in range(k+1)})
 @lru_cache(None)
 def I(lo,hi,s,u,v):
  if s==-1:c=2*sum(a[lo:hi+1])-2*sum(beta[lo:hi])
  else:c=2*sum(beta[lo-1:hi+1])-2*sum(a[lo:hi+1])
  den=2*n+u+v+c
  assert den>0,(a,b,n,lo,hi,s,u,v,den)
  val=F(0)
  for j in range(lo,hi+1):
   A=sum(w*I(lo,j-1,s,u,h) for h,w in opts[j-1].items()) if j>lo else F(1)
   B=sum(w*I(j+1,hi,s,h,v) for h,w in opts[j].items()) if j<hi else F(1)
   val+=A*B
  return val/den
 @lru_cache(None)
 def tail(lo,s,u):
  if lo==mm:return F(1)
  return sum(w*I(lo,j,s,u,h)*tail(j+1,-s,h) for j in range(lo,mm) for h,w in opts[j].items())
 Z=sum(w*(tail(1,1,h)+tail(1,-1,h)) for h,w in opts[0].items())
 k=int(2*lam)
 return Z*prod(n+j for j in range(1,k))/factorial(k-1)*(lam/x)**(mm-1)
def multiply(p,q,upto=None):
 n=len(p)+len(q)-1
 if upto is not None:n=min(n,upto)
 w=[F(0)]*n
 for i,u in enumerate(p):
  if not u:continue
  for j,v in enumerate(q[:max(0,n-i)]):w[i+j]+=u*v
 return w
def inverse(a,k):
 b=[1/a[0]]
 for i in range(1,k):
  b.append(-sum(a[j]*b[i-j] for j in range(1,i+1) if j<len(a))/a[0])
 return b
def horner_at(a,y,k):
 c=[F(0)]*k
 for v in reversed(a):
  for j in reversed(range(1,k)):c[j]=c[j]*y+c[j-1]
  c[0]=c[0]*y+v
 return c
def hz(u,k):
 # rationals plus the relevant ordinary-zeta coefficient; for k=1 omit
 # common divergent harmonic term and its fractional-class log-2 term.
 assert u>0 and u.denominator in (1,2)
 if u.denominator==1:return -sum(F(1,j**k) for j in range(1,int(u))),1
 return -sum(1/F(2*j+1,2)**k for j in range(int(u-F(1,2)))),2**k-1
def kern(a,t,lam,K):
 Z=[F(0)]*(K+1)
 if not a:
  u,c=hz(lam,2*t);Z[0]=u;Z[t]=c
  return Z
 for k in range(1,t+1):
  w=F((-1)**(t-k)*comb(2*t-k-1,t-k),1)/(2*a)**(2*t-k)
  p,h=hz(lam-a,k);r,j=hz(lam+a,k)
  Z[0]+=w*(p+(-1)**k*r)
  if k%2:
   assert h==j
  else:Z[k//2]+=w*(h+j)
 return Z
def template(lam,m):
 d=m-1;I=d//2
 poles={F(0):(d+I)//2}
 for i in range(1,int(2*lam)):
  poles[F(i,2)]=d if i%2 else m+I
 return poles
@lru_cache(None)
def quadrature(q,m):
 lam=q-1;poles=template(lam,m);L=sum(poles.values())
 K=max([(m-1)//2,*[k//2 if a else k for a,k in poles.items()]])
 nodes=[(lam+n)**2 for n in range(L)]
 S0=[F(1)]
 for y in nodes:S0=multiply(S0,[-y,F(1)])
 data=[]
 for a,k in poles.items():
  y0=a*a
  U=[F(1)]
  for b,r in poles.items():
   if a==b:continue
   dd=y0-b*b
   U=multiply(U,[comb(r,i)*dd**(r-i) for i in range(min(k-1,r)+1)],k)
  invU=inverse(U,k)
  basis=[kern(a,t,lam,K) for t in range(1,k+1)]
  data.append((y0,k,invU,basis))
 W=[]
 for j,y in enumerate(nodes):
  # exact synthetic division by y−y_j
  Y=[F(0)]*L;Y[-1]=S0[-1]
  for k in reversed(range(L-1)):Y[k]=S0[k+1]+y*Y[k+1]
  assert S0[0]+y*Y[0]==0
  M=prod((y-a*a)**k for a,k in poles.items())/prod(y-z for z in nodes if z!=y)
  ww=[F(0)]*(K+1)
  for y0,k,invU,basis in data:
   ss=multiply(horner_at(Y,y0,k),invU,k)
   for i,c in enumerate(ss):
    if not c:continue
    for z,v in enumerate(basis[k-i-1]):
     if v:ww[z]+=c*v
  W.append(tuple(x*M for x in ww))
 return tuple(W)
def ans(a,b,q):
 a=tuple(map(F,a));b=tuple(map(F,b));q=F(q)
 mm=len(a);assert mm==len(b) and all(t.denominator==1 for t in b)
 E=tuple([(0,i) for i in range(1,mm+1)]+[(i,i%mm+1) for i in range(1,mm+1)])
 assert gutil.convergent(E,a+b,q)
 W=quadrature(q,mm)
 Z=[F(0)]*len(W[0])
 for n,ww in enumerate(W):
  f=mode_num(a,b,q,n)
  for j,c in enumerate(ww):Z[j]+=f*c
 norm,degree=pref_shift(a,b,q)
 return degree,tuple(v*norm for v in Z)
if __name__=='__main__':
 tests=[(F(7,2),(3,3,F(1,2),3,3),(1,1,1,1,1)),
        (F(7,2),(1,1,F(3,2),1,1),(2,2,3,2,3)),
        (F(17,2),(8,8,F(15,2),8,2),(1,1,1,1,5)),
        (F(17,2),(3,3,F(7,2),3,3),(5,5,5,5,7))]

 targets=[
   (4,(F(32,135),F(0),F(0),F(0))),
   (4,(F(13132,45),-F(2464,45),-F(11925,64),F(0))),
   (4,(F(11,31850),-F(669,3276800),F(0),F(0))),
   (4,(F(5280902423512222592,44166999751875),-F(29298986534912,1011635625),-F(63411934205007,954204160),F(0))),
 ]
 for (q,a,b),want in zip(tests,targets):
  t=monotonic();got=ans(a,b,q)
  assert got==want,(q,a,b,got,want)
  print('exact mode-interpolated master',q,a,b,got,'seconds',monotonic()-t,flush=True)


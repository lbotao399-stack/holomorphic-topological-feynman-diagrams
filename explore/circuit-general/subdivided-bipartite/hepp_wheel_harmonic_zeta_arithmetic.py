from functools import lru_cache
from fractions import Fraction as F
from math import factorial,prod
from time import monotonic
import sympy as S
from sympy import Rational as R
import halfq,gutil
N=S.Symbol('n')
@lru_cache(None)
def coeff(k,j,n,lam):
 if j<0 or j>k:return S.S.Zero
 if k==0:return S.S.One if j==0 else S.S.Zero
 L=coeff(k-1,j,n,lam)+coeff(k-1,j-1,n,lam)
 if n!=0:L-=n/(n-1+lam)*coeff(k-1,j,n-1,lam)
 L-=(n+2*lam)/(n+1+lam)*coeff(k-1,j-1,n+1,lam)
 return S.cancel(L)
def MR(a,b,q,n):
 lam=q-1;m=len(a);d=m-1
 # rim vertex 0 is the anchored unit point; edge j goes j→j+1.
 beta=[q-z for z in b]
 v=list(range(1,m))
 opts=[]
 for e in range(m):
  k=int(b[e])-1
  opts.append({2*j:w for j in range(k+1) if (w:=coeff(k,j,n,lam))!=0})
 @lru_cache(None)
 def IC(lo,hi,sg,u,w):
  assert lo<=hi
  if sg<0:L=2*sum(a[lo:hi+1])-2*sum(beta[lo:hi])
  else:L=-2*sum(a[lo:hi+1])+2*sum(beta[lo-1:hi+1])
  drop=2*n+u+w+L
  out=S.S.Zero
  for j in range(lo,hi+1):
   if j>lo:
    t=sum(c*IC(lo,j-1,sg,u,s) for s,c in opts[j-1].items())
   else:t=S.S.One
   if j<hi:
    z=sum(c*IC(j+1,hi,sg,s,w) for s,c in opts[j].items())
   else:z=S.S.One
   out+=t*z
  return S.cancel(out/drop)
 @lru_cache(None)
 def tail(lo,sg,u):
  if lo==m:return S.S.One
  return S.cancel(sum(c*IC(lo,h,sg,u,w)*tail(h+1,-sg,w)
                      for h in range(lo,m) for w,c in opts[h].items()))
 Z=sum(c*(tail(1,1,u)+tail(1,-1,u)) for u,c in opts[0].items())
 k=int(2*lam)
 C=prod(n+j for j in range(1,k))/factorial(k-1)
 Z=S.cancel(Z*C*(lam/(n+lam))**d)
 return Z
def Hsum(z0,N0):
 z=S.apart(z0,N)
 rat=S.S.Zero;lh=S.S.Zero;h=S.S.Zero;out={}
 for term in S.Add.make_args(z):
  u,v=S.fraction(term);v=S.Poly(v,N);k=v.degree()
  if k==0:
   assert u==0,('nonsummable polynomial',term)
   continue
  c=v.nth(k-1)/v.LC()/k
  w=u/v.LC()
  assert not w.has(N) and S.expand(v.as_expr()-v.LC()*(N+c)**k)==0
  q=R(N0)+c
  assert q.q in (1,2),(q,term)
  while q<=0:
   assert q!=0,(q,term)
   rat+=w/q**k
   q+=1
  if k==1:
   h+=w
   if q.q==2:
    lh+=2*w
    rat-=w*sum(1/(R(1,2)+i) for i in range(int(q-R(1,2))))
   else:rat-=w*sum(R(1,i) for i in range(1,int(q)))
  elif q.q==2:
   out[k]=out.get(k,0)+w*(2**k-1)
   rat-=w*sum(1/(R(1,2)+i)**k for i in range(int(q-R(1,2))))
  else:
   out[k]=out.get(k,0)+w
   rat-=w*sum(R(1,i**k) for i in range(1,int(q)))
 assert not h,h
 return rat,lh,{k:v for k,v in out.items() if v}
def ev(a,b,q):
 a=tuple(map(R,a));b=tuple(map(R,b));q=R(q)
 assert len(a)==len(b) and sum(a+b)==len(a)*q
 assert all(z.q==1 for z in b)
 m=len(a)
 E=tuple([(0,i) for i in range(1,m+1)]+[(i,i%m+1) for i in range(1,m+1)])
 assert gutil.convergent(E,tuple(map(F,a+b)),F(q))
 # Move the unique half-index spoke to the anchored vertex.
 if any(x.q==2 for x in a):
  j=next(i for i,x in enumerate(a) if x.q==2)
  a=a[j:]+a[:j];b=b[j:]+b[:j]
 k=int(max(b)-1)
 z=MR(a,b,q,N)
 roots=S.roots(S.fraction(z)[1],N)
 assert sum(roots.values())==S.degree(S.fraction(z)[1],N)
 assert all(j.is_Rational and j.q in (1,2) for j in roots)
 if roots:k=max(k,1+int(S.floor(max(roots))))
 assert all(j<k for j in roots)
 rat,lh,og=Hsum(z,k)
 rat+=sum(MR(a,b,q,R(i)) for i in range(k))
 g=halfq.gamma(F(q));fac=F(2)**(m-1)/g[0]**m;halves=-m*g[1]
 for x in a+b:
  g=halfq.gamma(F(q-x));fac*=g[0];halves+=g[1]
 return halves,S.expand(fac*(rat+lh*S.log(2)+sum(c*S.zeta(i) for i,c in og.items()))),S.factor(z)

if __name__=='__main__':
 import sys
 for lam in (R(1,2),R(5,2),R(15,2)):
  for k in range(4):
   for j in range(k+1):
    assert S.cancel(coeff(k,j,-N-2*lam,lam)-coeff(k,k-j,N,lam))==0
 for size in range(1,7):
  for arrows in range(1<<(size-1)):
   filters=[]
   for subset in range(1,1<<size):
    ok=True
    for i in range(size-1):
     a,b=i,i+1
     if (arrows>>i)&1:a,b=b,a
     # x_a <= x_b on this cone.
     if subset&(1<<a) and not subset&(1<<b):ok=False;break
    if ok:filters.append(subset)
   for ss in filters:
    conn=[]
    for v in range(size):
     if ss&(1<<v) and (v==0 or not ss&(1<<(v-1))):
      e=v
      while e+1<size and ss&(1<<(e+1)):e+=1
      conn.append(sum(1<<j for j in range(v,e+1)))
    assert all(x in filters for x in conn)
    for x in conn:
     assert sum(((x>>v)&1)!=((x>>(v+1))&1) for v in range(-1,size) if v>=0)+int(bool(x&1))==2
 print('Gegenbauer reflection and interval filter controls pass',flush=True)
 data=[(R(7,2),(3,3,R(1,2),3,3),(1,1,1,1,1),4,R(32,135)),
       (R(7,2),(3,3,R(1,2),3,3,3,2),(1,1,1,1,1,1,1),6,R(3808,405)-R(128,135)*S.pi**2)]
 if '--physical-control' in sys.argv:
  data.append((R(17,2),(8,8,R(15,2),8,2),(1,1,1,1,5),4,R(11,31850)-R(223,6553600)*S.pi**2))
 for q,a,b,p0,ans in data:
  t=monotonic()
  p1,v,mode=ev(a,b,q)
  assert p1==p0 and S.expand(v-ans)==0,(q,v,ans)
  assert S.cancel(mode-mode.subs(N,-N-2*(q-1)))==0
  print('guarded exact harmonic wheel',q,len(a),'value',p1,v,'mode',mode,'seconds',monotonic()-t,flush=True)


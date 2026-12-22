import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial
from pathlib import Path
from hashlib import sha256
z=Path(sys.argv[1]).read_bytes(); assert sha256(z).hexdigest()=='f0d5712e7b95b8b75e18a85a24c1be294a2eaee4bd512e4c1a077b43c3807472'
z=z.decode(); D={}; exec(z.split('Kints=',1)[0],D)
K0,K1,h,hJ,c0,J,invJ,e,old,I,ind=(D[k] for k in 'K0 K1 h hJ curr0 Jmax invJ e old I ind'.split())
base=1<<32
full=[abs(D['det8'](j)) for j in combinations(range(17),8)]
assert len(full)==24310 and max(full)==1 and sum(full)==6787
assert D['A0'].det()>0
assert max(F(D['a'][S&~u],D['a'][S]*D['prod'](D['L'][i] for i in range(4) if u&(1<<i))) for S in range(16) for u in range(16) if u&S==u and u.bit_count()<=2)<7
assert invJ<1253
R=F(1,10**6); A=F(9,1-9*R)  # ratio error per raw max displacement
# Bound changes in compact quotient control using |numerator difference| <=b eps
# and |denominator difference| <=eps.
assert (1+R)**8-1<9*R
raw=lambda x,b: A*(x+b)
roundu=lambda x:F(-(-(x*base)).__floor__(),base)
DH=[raw(x,56) for x in h]
DG=[raw(x,56*1253) for x in hJ]
DS=[DH[i]+(hJ[i]+R*DG[i])*188 for i in range(old)]
# Total u_e change <=188 delta; delta j − u_i after own compensation <=1373 delta.
assert 17*11*(1+9*R)/(1-9*R)<188
assert 7*(9+17*11)*(1+9*R)/(1-9*R)<1373
def leaves(q):
 def up(x,d): return roundu(x) + q*roundu(d)
 H=[up(h[i],DH[i]) for i in range(old)]
 pair=[]
 for i in range(old):
  row=[]
  for j in range(old):
   if e in (i,j): row.append((H[j if i==e else i],F(0))); continue
   b0=up(K0[i][j],raw(K0[i][j],56))
   u,v=(i,j) if h[i]*hJ[j]<=h[j]*hJ[i] else (j,i)
   b1=h[u]*hJ[v]
   db1=DH[u]*(hJ[v]+R*DG[v])+h[u]*DG[v]
   row.append((b0,up(b1,db1)))
  pair.append(row)
 cur=[[(0,0,up(c0[i],raw(c0[i],63)+1373)),(1,0,up(h[i],DS[i])),(1,1,up(hJ[i],DG[i]))] if i!=e else
      [(0,0,up(J,raw(J,J)+188)),(0,1,F(1))] for i in range(old)]
 return pair,cur,H,up(invJ,raw(invJ,invJ))
def poly(q):
 pair,cur,hm,inv=leaves(q)
 @lru_cache(None)
 def Haf(S):
  if S==0:return [F(1)]
  i,*js=ind(S); T=S^(1<<i); out=[F(0)]*(1+S.bit_count()//2)
  for j in js:
   p0,p1=pair[i][j]
   for k,u in enumerate(Haf(T^(1<<j))):out[k]+=p0*u;out[k+1]+=p1*u
  return out
 @lru_cache(None)
 def mix(S):
  return D['prod'](hm[i] for i in ind(S) if i!=e)
 @lru_cache(None)
 def cpoly(S):
  if S==0:return {(0,0):F(1)}
  i,*_=ind(S); r={}
  for (a,b),x in cpoly(S^(1<<i)).items():
   for c,d,y in cur[i]:
    if a+c<=6 and b+d<=7:r[a+c,b+d]=r.get((a+c,b+d),F(0))+x*y
  return r
 ret={}
 for S,comp,w in I:
  f=cpoly(comp); qq={}
  for l in range(5):
   for T in combinations(ind(S),2*l):
    M=sum(1<<i for i in T); E=int(e in T)
    for n,x in enumerate(Haf(S^M)):
     if n+l-E<=6:
      key=l,E,n+l-E;qq[key]=qq.get(key,F(0))+x*mix(M)
  for (l,E,n0),x in qq.items():
   v=x*inv**(l-E+1)
   for (p,k),y in f.items():
    n=n0+p
    if n<=6 and v*y:
     assert n>=l+k-1
     ret[l,k,n]=ret.get((l,k,n),F(0))+v*y
 return ret
A0=min(D['a'][S]*D['prod'](D['L'][i] for i in range(4) if S&(1<<i)) for S in range(16))
Aroot=D['isqrt'](A0)
old_int=F(D['prod'](D['L'])*16,81*A0*Aroot)
# Witness positive coefficient domination of the complex measure change
# using |(1+j)^(-3/2)-1| <= (3/2)|j|*(1-|j|)^(-5/2).
assert (F(27,2*14))**2 < (1-9*R)**5
P0=poly(F(0)); P1=poly(R)
bound={}
for key,p1 in P1.items():
 l,k,n=key;p0=P0.get(key,F(0))
 B=(p1*(1+14*R)-p0)*(old_int*10**28*2**l*factorial(n))/R
 Q=[F(1)]
 for u in [-i for i in range(l)]+[F(2*j+3,2) for j in range(n+1,7)]:
  V=[F(0)]*(len(Q)+1)
  for i,v in enumerate(Q):V[i]+=v;V[i+1]+=v*u
  Q=V
 for j,v in enumerate(Q):
  m=j+1+n-l-k
  bound[k,m]=bound.get((k,m),F(0))+B*abs(v)
M=max(bound.values())
assert max(bound,key=bound.get)==(6,0) and -(-M).__floor__()==20957128610073572526336861
assert M*F(4,10**35)<F(1,10**9)
print('max sensitivity / raw displacement:',-(-M).__floor__(), 'at', max(bound,key=bound.get))
print('approx',float(M))
for k in range(8): print(k,float(max(v for (a,b),v in bound.items() if a==k)))
for i in range(25,50):
 if M*F(1,10**i)<F(1,10**9):print('first sufficient decade',i);break


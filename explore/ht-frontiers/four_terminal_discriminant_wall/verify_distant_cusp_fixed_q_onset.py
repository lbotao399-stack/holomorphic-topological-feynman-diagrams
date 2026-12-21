from fractions import Fraction as Q
from math import isqrt
def rational(a,b):return Q(str(a)),Q(str(b))
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def prod(a,b):
 v=[x*y for x in a for y in b];return min(v),max(v)
def inv(a):
 assert a[0]*a[1]>0
 return 1/a[1],1/a[0]
def iv(n):return Q(n),Q(n)
def quot(a,b):return prod(a,inv(b))
def sqrt(a):
 k=10**15
 h=lambda x:isqrt(x.numerator*k*k//x.denominator)
 return Q(h(a[0]),k),Q(h(a[1])+1,k)
def powi(a,n):
 b=iv(1)
 for i in range(n):b=prod(a,b)
 return b
r=Q(1,10**8)
bc=Q('2.96977201305827');tc=Q('.778816949895499')
b=(bc-r,bc+r);t=(tc-r,tc+r)
k=quot(t,plus(iv(1),t))
z=inv(b)
q=prod(plus(iv(1),z),k)
qb=neg(prod(k,powi(z,2)))
qt=quot(plus(iv(1),z),powi(plus(iv(1),t),2))
A=rational(-.122853,-.122517)
Ga=rational(.02320,.02337)
S=rational(1.388,1.390)
K=neg(plus(qb,prod(A,qt)))
assert K[0]>0
zs=quot(powi(z,2),K)
xw=quot(S,sqrt(K))
zt=quot(prod(prod(iv(2),Ga),prod(qt,powi(z,2))),prod(powi(K,2),sqrt(K)))
qw=quot(q,powi(plus(plus(iv(1),z),neg(q)),2))
tw=prod(qw,zt)
for name,v in [('q_c',q),('K',K),('z motion',zs),('phase separation half',xw),('z full width',zt),('t full width',tw)]:
 print(name,*map(float,v))
assert Q('.58')<q[0]<q[1]<Q('.59')
assert Q('.09')<K[0]<K[1]<Q('.12')
assert Q('3')<xw[0]<xw[1]<Q('6')
assert Q('.676')<zt[0]<zt[1]<Q('.684')
assert Q('.701')<tw[0]<tw[1]<Q('.709')

# Explicit q continuation of the already certified whole b tube.
rt=Q(101,10**8) # tube radius plus cusp center uncertainty, outward.
bt=(bc-rt,bc+rt);tt=(tc-rt,tc+rt)
K0=quot(tt,plus(iv(1),tt))
Zt=inv(bt)
A0=rational(-.124,-.121)
dqb=neg(prod(K0,powi(Zt,2)));dqt=quot(plus(iv(1),Zt),powi(plus(iv(1),tt),2))
D0=neg(plus(dqb,prod(A0,dqt)))
D=rational(.099,.104)
assert D[0]<D0[0]<D0[1]<D[1]
assert D[0]*Q(1,10**7)>Q(9,10**9)
W=prod(powi(Zt,2),quot(prod(dqt,rational(.0382,.0558)),prod(powi(D,2),sqrt(D))))
print('explicit nonasymptotic fixed-q full z width interval',*map(float,W))
assert Q('.5')<W[0]<W[1]<Q(1)

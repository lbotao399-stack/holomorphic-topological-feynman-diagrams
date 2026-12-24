from math import isqrt,factorial
from fractions import Fraction as F
S=2**56
def I(q):
 q=F(q)*S;return q.numerator//q.denominator,-((-q.numerator)//q.denominator)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 p=[x*y for x in a for y in b];return min(p)//S,-((-max(p))//S)
def div(a,b):
 assert b[0]>0
 p=[(x*S,y) for x in a for y in b]
 return min(x//y for x,y in p),max(-((-x)//y) for x,y in p)
def sqrt(a):
 lo=isqrt(max(0,a[0])*S); hi=isqrt(a[1]*S)
 return lo,hi+(hi*hi<a[1]*S)
one=S,S
coef=[[I(F((-1)**k,factorial(2*k+j))) for k in range(11)] for j in [0,1]]
cE=[I(F((-1)**k,factorial(k))) for k in range(25)]
assert F(5,2)**22/factorial(22)<F(1,10**11)
assert F(5,2)**25/factorial(25)<F(1,10**11)
err=I(F(1,10**11))[1]
def poly(x,c):
 t=c[-1]
 for y in c[-2::-1]:t=add(mul(t,x),y)
 return t
def trig(x,j):
 m=(x[0]+x[1])//2
 y=(m,m); p=poly(mul(y,y),coef[j]); p=mul(p,y) if j else p
 e=err+(x[1]-x[0]+1)//2
 return p[0]-e,p[1]+e
def em(x):
 m=(x[0]+x[1])//2
 p=poly((m,m),cE)
 e=err+(x[1]-x[0]+1)//2 # exp(-x) is 1-Lipschitz on x>=0
 return p[0]-e,p[1]+e
def enclose(R,N):
 rr=I(R); sr=trig(rr,1); cr=trig(rr,0); s2=mul(sr,sr)
 m=(0,0); n=(0,0)
 for i in range(N):
  y=(i*S//N,(i+1)*S//N)
  y2=mul(y,y); x=sub(one,y2); a=mul(y,sqrt(sub(I(2),y2)))
  h=mul(mul(y,x),em(mul(rr,a)))
  t=mul(rr,x); st=trig(t,1);ct=trig(t,0)
  m=add(m,neg(div(mul(h,st),sr)))
  br=sub(sub(mul(mul(x,ct),sr),mul(st,cr)),mul(mul(a,st),sr))
  n=add(n,neg(div(mul(h,br),s2)))
 return tuple(F(v,N*S) for v in m),tuple(F(v,N*S) for v in n)
N=8192
f1,d1=enclose(F(223,100),N);f2,d2=enclose(F(9,4),N);fm,dm=enclose(F(56,25),N)
for a,b,c in [('223/100',f1,d1),('9/4',f2,d2),('56/25',fm,dm)]:
 print(a,tuple(map(float,b)),tuple(map(float,c)))
assert d1[0]>0 and dm[1]<0 and d2[1]<0
# strict concavity; tangent at 11/5 bounds maximum for R in the interval.
Mlo=fm[0]; Mhi=f1[1]+d1[1]*F(1,100)
print('certified interior maximum value interval:',float(Mlo),float(Mhi))
assert Mlo>F(-734,10000) and Mhi<F(-731,10000)

from math import isqrt, factorial
from fractions import Fraction as F
import sys
S=2**48
def I(q):
 q=F(q)*S;return q.numerator//q.denominator,-((-q.numerator)//q.denominator)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 p=[x*y for x in a for y in b];return min(p)//S, -((-max(p))//S)
def div(a,b):
 assert b[0]>0
 p=[(x*S,y) for x in a for y in b]
 return min(x//y for x,y in p),max(-((-x)//y) for x,y in p)
def sqrt(a):
 x=isqrt(max(0,a[0])*S);y=isqrt(a[1]*S)
 return x,y+(y*y<a[1]*S)
def sq(a):
 x=max(abs(a[0]),abs(a[1]))
 y=min(abs(a[0]),abs(a[1])) if a[0]*a[1]>0 else 0
 return y*y//S, -((-(x*x))//S)
def max0(a):return tuple(max(0,x) for x in a)
zero=0,0
one=S,S
piI=I(F('3.141592653589793238462643383279'))[0],I(F('3.141592653589793238462643383280'))[1]
# Check decimal pi enclosure against Machin, with rational alternating tails.
def atanI(x,n):
 y=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
 w=y+(-1)**n*x**(2*n+1)/(2*n+1)
 return min(y,w),max(y,w)
a,b=atanI(F(1,5),24);c,d=atanI(F(1,239),12)
assert F('3.141592653589793238462643383279')<16*a-4*d
assert 16*b-4*c<F('3.141592653589793238462643383280')
# Taylor with exact outward rounding on the evaluation interval at a scalar angle center.
coef=[[I(F((-1)**i,factorial(2*i+j))) for i in range(13)] for j in range(2)]
assert F(22,7)**26/factorial(26)<F(1,10**13)
err=I(F(1,10**13))[1]
def trig(u,multiple):
 u=mul(u,I(multiple)); kind=1
 # sin(pi*u/2) or cos(4*pi*u)
 period=2*S
 m=(u[0]+u[1])//2
 nn=(m+period//2)//period
 v=m-nn*period
 theta=mul((v,v),piI)
 theta2=sq(theta)
 h=coef[kind][-1]
 for c in coef[kind][-2::-1]:h=add(mul(h,theta2),c)
 if kind:h=mul(h,theta)
 dev=(u[1]-u[0]+1)//2
 lip=mul((0,dev),piI)[1]+err
 return max(-S,h[0]-lip),min(S,h[1]+lip)
def tpoint(x,y):
 X=x,x;Y=y,y
 eta=sub(one,sq(Y));z=sqrt(sub(one,sq(eta)))
 return div(mul(X,z),sqrt(sub(one,sq(mul(X,eta)))))
def interval(x,y,Qmultiple):
 eta=sub(one,sq(y))
 den=sqrt(sub(I(2),sq(y)))
 dx=sub(one,sq(mul(x,eta)))
 dy=sub(one,sq(eta))
 dif=add(mul(dx,sqrt(dx)),mul(dy,sqrt(dy)))
 lo=tpoint(x[0],y[0] if x[0]>=0 else y[1])[0]
 hi=tpoint(x[1],y[1] if x[1]>=0 else y[0])[1]
 t=lo,hi
 u=div(sub(one,t),add(one,t))
 pref=div(mul(mul(sq(sq(eta)),sq(sub(one,x))),mul(add(one,t),dif)),den)
 if pref[1]<=0:return zero
 return mul(pref,mul(trig(u,F(1,2)),trig(u,Qmultiple)))
def truncate(N,Qmultiple):
 xa=-63*S//64; xb=63*S//64
 lx=hx=0
 for j in range(N):
  y=j*S//N,(j+1)*S//N
  for i in range(N):
   x=xa+(xb-xa)*i//N,xa+(xb-xa)*(i+1)//N
   lo,hi=interval(x,y,Qmultiple);lx+=lo;hx+=hi
 # N a power of 2; same area per cell exactly.
 area=F(xb-xa,S*N*N)
 lo=F(lx,S)*area; hi=F(hx,S)*area
 omitted=8*F(1,64)**2+F(4,3)*F(1,64)**3
 print(Qmultiple,N,float(lo),float(hi),'with omitted tails',float(lo-omitted),float(hi+omitted),flush=True)
 return lo-omitted,hi+omitted

for Qmultiple in [F(5,2),F(63,32)]:
 for N in [32,64,128,256,512,1024]:
  lo,hi=truncate(N,Qmultiple)
  if lo>0:
   print("positive certified",Qmultiple,N,flush=True)
   break
 else: raise ValueError("refine")


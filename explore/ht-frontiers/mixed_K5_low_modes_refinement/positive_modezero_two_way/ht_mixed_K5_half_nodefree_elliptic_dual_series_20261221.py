#!/usr/bin/env python3
"""Exact Fraction interval values and a,c derivatives of the actual K5 half pair."""
from fractions import Fraction as F
from math import isqrt
import argparse
PI=None
class I:
 def __init__(self,l,h=None):
  self.l=F(l);self.h=self.l if h is None else F(h)
  assert self.l<=self.h
 def __add__(a,b):
  b=it(b);return I(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-it(b)
 def __rsub__(a,b):return it(b)+-a
 def __mul__(a,b):
  b=it(b);p=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(min(p),max(p))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=it(b);assert b.l>0;return a*I(1/b.h,1/b.l)
 def __rtruediv__(a,b):return it(b)/a
 def overlap(a,b):return max(a.l,b.l)<=min(a.h,b.h)
def it(x):return x if isinstance(x,I) else I(x)
def sqrt(x):
 x=it(x); assert x.l>=0
 D=10**50
 def lower(q):return isqrt((q.numerator*D**2)//q.denominator)
 return I(F(lower(x.l),D),F(lower(x.h)+1,D))
def log_series(q,N=55):
 assert 1<=q<=2
 v=(q-1)/(q+1)
 w=v*v;t=v;ans=F(0)
 for k in range(N):ans+=t/(2*k+1);t*=w
 return I(2*ans,2*(ans+t/((2*N+1)*(1-w))))
LOG2=log_series(F(2))
def log(q):
 assert q>0
 j=0
 while q<1:q*=2;j-=1
 while q>=2:q/=2;j+=1
 return log_series(q)+j*LOG2
def atan_inv(m,N=55):
 ans=F(0);z=F(1,m)
 for j in range(N):ans+=(-1)**j*z/(2*j+1);z/=m*m
 a=ans+(-1)**N*z/(2*N+1)
 return I(min(ans,a),max(ans,a))
PI=16*atan_inv(5)-4*atan_inv(239)
K=1/(PI*sqrt(2))
def direct(z,N):
 assert 0<=z<=F(3,4) and N>=8
 S=[F(0)]*3
 b=F(1)
 for n in range(N+2):
  if n<N:
   S[0]+=b*z**n
   if n>=1:S[1]+=n*b*z**(n-1)
   if n>=2:S[2]+=n*(n-1)*b*z**(n-2)
  else:
   for k in range(3):
    if n!=N+k:continue
    # add the remaining first one or two derivative terms before its requested start
    # terms already summed n<N; these two individual terms are included below instead
    pass
  if n==N: bn=b
  b*=F((4*n+1)*(4*n+3),16*(n+1)*(n+2))
 # Start all tails with original series index n=N; for derivative k
 # ratio upper z*(N+1)/(N+1-k), monotonically decreasing after N.
 fall=1;ans=[]
 for k in range(3):
  if k:fall*=N+1-k
  ratio=z*F(N+1,N+1-k)
  assert ratio<1
  ans.append(I(S[k],S[k]+fall*bn*z**(N-k)/(1-ratio)))
 return ans
def contact(t,N):
 assert 0<t<=F(1,4) and N>=1
 minuslog=-log(t)
 kn=6*LOG2-F(16,3);an=F(1); tn=F(1); w=1-t
 U=I(0);V=I(0);W=I(0)
 for n in range(N):
  q=kn+minuslog
  assert q.l>=0
  U+=an*tn*t/F(n+1)*(q+F(1,n+1))
  V+=an*tn*q
  W+=an*(tn/t)*(1-n*q)
  an*=F((4*n+5)*(4*n+7),16*(n+1)**2)
  kn+=F(2,n+1)-F(4,4*n+5)-F(4,4*n+7)
  tn*=t
 L=minuslog.h; c=F(16,13)
 e0=c*tn*t*(L+1)/w
 e1=c*tn*L*((N+1)/w+t/w**2)
 e2=c*tn/t*((N+1)*(1+N*L)/w+(1+(2*N+1)*L)*t/w**2+L*t*(1+t)/w**3)
 return [K*(F(16,3)-U-I(0,e0)),K*(V+I(0,e1)),K*(W+I(-e2,e2))]
def geom(a,c,N,branch=None):
 assert 0<=a<=c and c>0
 Q=(a+c)/2;B=(c-a)/2; r=B/Q; z=r*r
 if z==1:
  assert branch is None
  return {'value':K*F(8,3)/sqrt(Q)}
 f,g,h=contact(1-z,N) if branch=='log' or (branch is None and z>F(3,4)) else direct(z,N)
 Sq=sqrt(Q); scale=2*Sq
 rp=[(-1-r)/(2*Q),(1-r)/(2*Q)];zp=[2*r*x for x in rp]
 out={'value':f/scale}
 for i,n in enumerate(('a','c')):
  out['d'+n]=g*zp[i]/scale-f/(8*Q*Sq)
  for j,m in enumerate(('a','c')):
   if j<i:continue
   zpp=2*rp[i]*rp[j]-r*(rp[i]+rp[j])/Q
   out['d'+n+m]=3*f/(32*Q*Q*Sq)-g*(zp[i]+zp[j])/(8*Q*Sq)+(h*zp[i]*zp[j]+g*zpp)/scale
 return out
def show(a):
 D=10**24
 def text(n):return ('-' if n<0 else '')+f'{abs(n)//D}.{abs(n)%D:024d}'
 return '['+text((a.l.numerator*D)//a.l.denominator)+','+text(-((-a.h.numerator*D)//a.h.denominator))+']'
def fixtures():
 d=direct(F(3,4),96)
 t=contact(F(1,4),34)
 assert all(x.overlap(y) for x,y in zip(d,t))
 for z in [F(0),F(1,10),F(1,2),F(3,4)]:
  f=direct(z,96);assert f[0].l>=1 and f[1].l>0 and f[2].l>0
 z=direct(F(0),96)
 assert z[0].l==z[0].h==1 and z[1].l==z[1].h==F(3,32) and z[2].l==z[2].h==F(35,512)
 for a,c in [(F(1),F(1)),(F(1,64),F(1)),(F(1,10**12),F(3,4)),(F(0),F(1))]:
  result=geom(a,c,96 if a>=F(1,64) else 34)
  assert result['value'].l>0
  print('a',a,'c',c,' '.join(k+'='+show(v) for k,v in result.items()))
 print('exact overlap at z=3/4 for value/first/second and z=0 coefficients')
if __name__=='__main__':
 a=argparse.ArgumentParser(); a.add_argument('a',nargs='?');a.add_argument('c',nargs='?');a.add_argument('--terms',type=int,default=80);o=a.parse_args()
 if o.a is None:fixtures()
 else:
  assert o.c is not None
  print(' '.join(k+'='+show(v) for k,v in geom(F(o.a),F(o.c),o.terms).items()))

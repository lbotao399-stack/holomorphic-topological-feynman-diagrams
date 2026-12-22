import sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb
base=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(base).hexdigest()=='b7fd6703acb842f6a82f8b3a654235fd26fd217cfb2b1096e00c421f45e6a83c'
prefix=base.split(b'print("prek"',1)[0]
assert hashlib.sha256(prefix).hexdigest()=='1d12f26b13f0c27e0ab95b9d2ae3bba9b83df4f44a10167b9cef0efe6ea6b467'
exec(prefix.decode())
Z,den=s.fraction(s.factor(d(B)-A))
pol=-2*x*(bs-1)*(bs+1)*(x-1)**2*((bs+1)*x-2*bs)**3
assert s.factor(Z.subs(t,1)-pol)==0
assert s.factor(den.subs(t,1)-96*(bs-1)*(x-1)**3*((bs+1)*x-2*bs)**2)==0
A0=bs*(bs-1)*((bs+5)*t*t+(10*bs-2)*t-7*bs-7)
B0=-bs**3*(1+t)**2+bs*bs*(-12*t*t+10*t+6)+bs*(15*t*t-18*t+7)+10*t*t-14*t
assert s.factor(A0.subs(t,1)-4*bs*(bs-1)**2)==0
assert s.factor(B0.subs(t,1)+4*(bs+1)*(bs-1)**2)==0
for b,sg in ((F('1.53320'),1),(F('1.53321'),-1)):
 q=(1+1/b)/2
 a=[F(comb(2*j,j),4**j)**2*q**j for j in range(160)]
 D=sum(a);N=sum(c*F(2*j+1,2*j+2) for j,c in enumerate(a));T=q**160/(1-q)
 l,h=2*q*N/(D+T)-1,2*q*(N+T)/D-1
 print(b,(10**12*l).__floor__(),(10**12*h).__ceil__())
 assert (l>0 if sg==1 else h<0)
print('PASS t=1 monotone-density factor and exact b_C bracket')

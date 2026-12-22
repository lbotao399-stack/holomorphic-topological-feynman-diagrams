import sys,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb
import sympy as s
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
x,z,k=s.symbols('x z k')
L=json.loads(raw)[0]
U=sum(s.Rational(n,d)*x**i*z**j*k**l for ((i,j,l),n,d) in L)
b0,b1=map(F,['1.22698542421','1.22698542422']); zl,zh=1/b1,1/b0; ql,qh=(1+zl)/2,(1+zh)/2
M=500
mu=[F(comb(2*j,j),4**j) for j in range(M+20)]
for b,sg in [(b0,1),(b1,-1)]:
 q=(1+1/b)/2
 D=sum(mu[j]**2*q**j for j in range(M+1));N=sum(mu[j]**2*q**j*F(2*j+1,2*j+2) for j in range(M+1))
 T=q**(M+1)/(1-q)
 lo,hi=(8*q-1)*N/(D+T)-1*4,(8*q-1)*(N+T)/D-4
 print('zero phase b faces 1e12',(10**12*lo).__floor__(),(10**12*hi).__ceil__())
 assert lo>0 if sg>0 else hi<0
assert F((2*M+7)**2,(2*M+5)**2)*qh<F(92,100)
T=F((2*M+5)**2,3)*qh**(M+1)/(1-F(92,100))
from functools import lru_cache
@lru_cache(None)
def moment(i,q):
 return sum(F((2*j+3)*(2*j+1),3)*mu[j]*mu[j+i]*q**j for j in range(M+1))
vals=[]
for X in (k,z):
 P=s.Poly(s.expand(((1-(1+z)*k*x)*s.diff(U,X)+s.Rational(3,2)*x*s.diff((1+z)*k,X)*U).subs(k,s.Rational(1,2))),x,z)
 lo=hi=0
 for (i,j),c in P.terms():
  c=F(c); a=zl**j*moment(i,ql);b=zh**j*(moment(i,qh)+T)
  lo+=c*(a if c>=0 else b);hi+=c*(b if c>=0 else a)
 vals.append((lo,hi)); print(X,(10**9*lo).__floor__(),(10**9*hi).__ceil__())
(kl,kh),(zl0,zh0)=vals
assert kh<0 and zl0>0
lo=b1*b1*kl/(4*zl0); hi=b0*b0*kh/(4*zh0)
print('b_Z slope 1e9',(10**9*lo).__floor__(),(10**9*hi).__ceil__())
assert F('-6.460')<lo<hi<F('-6.459')

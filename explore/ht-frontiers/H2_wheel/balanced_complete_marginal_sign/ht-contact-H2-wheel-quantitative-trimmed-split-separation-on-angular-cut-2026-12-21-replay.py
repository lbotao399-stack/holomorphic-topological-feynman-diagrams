#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import product
import sympy as S
a,b,c,d,e,f=S.symbols('a b c d e f',real=True)
G=S.Matrix([[a,b,c],[d,e,f]])
assert S.expand((G*G.T).det()-sum(G[:,[i,j]].det()**2 for i,j in [(0,1),(0,2),(1,2)]))==0
x,u=S.symbols('x u')
assert S.cancel(u**2/x+(1-u)**2/(1-x)-1-(u-x)**2/(x*(1-x)))==0

def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
 n=b[0]**2+b[1]**2
 p=mul(a,(b[0],-b[1]))
 return (p[0]/n,p[1]/n)
def sc(a,k):return (a[0]*k,a[1]*k)
def sq(a):return a[0]**2+a[1]**2
def star(c,a,b,x,y,z):return add(sc(c,x*y),add(sc(a,x*z),sc(b,y*z)))
rows=0
for T,a0,a1 in product(map(F,['-.99','-.5','-.25','-.001']),map(F,['-2','-1.5','-.5','0','.02','.5','3']),map(F,['0','.000001','.1','2','10'])):
 a=(a0,a1)
 if a in [(0,0),(-1,0),(T,0)]:continue
 b=div((T-a0,-a1),(1+a0,a1));c=mul(a,b)
 assert add(add(a,b),c)==(T,0)
 m=min(max(map(abs,k)) for k in [a,b,c])
 M=sum(sum(map(abs,k)) for k in [a,b,c])
 for delta in [F(1,20),F(1,5),F(2,5),F(1,2)]:
  bound=m*T*T*delta**4/(12*M*M)
  axis=sorted({delta,(delta+F(1,2))/2,F(1,2),(1-delta+F(1,2))/2,1-delta})
  for x,y,z in product(axis,repeat=3):
   U=star(c,a,b,x,y,z);V=star(c,a,b,1-x,1-y,1-z)
   assert max(sq(U),sq(V))>=bound**2
   rows+=1
print('Exact matrix and harmonic identities and',rows,'rational split comparisons passed.')


x,y,z=S.symbols('x y z',positive=True)
D=S.Matrix([x*y,x*z,y*z]).jacobian([x,y,z])
H=S.Matrix([[1,1,0],[1,0,1],[0,1,1]])
assert D==S.diag(x*y,x*z,y*z)*H*S.diag(1/x,1/y,1/z)
assert D.det()==-2*x*y*z
assert H.singular_values()==[2,1,1]
print('Exact original split chart Jacobian and singular values pass.')

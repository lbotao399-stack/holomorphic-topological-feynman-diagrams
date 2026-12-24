#!/usr/bin/env python3
from itertools import product
import json,sympy as S
CINPUT="{\"edges\":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],\"C\":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],\"I\":[2,3,6,7,10,12,14,15]}"
I=json.loads(CINPUT)
C=S.Matrix(I['C']); E=I['edges']; vs=[E.index(list(p)) for p in [(0,8),(1,2),(2,3),(0,4)]]
B=S.zeros(8)
for j in range(17):
 if j in vs: continue
 u=C[:,j];B+=(1000 if j in I['I'] or j==16 else 1)*u*u.T
X,Y,Z,V=[C[:,k] for k in vs]
xs,ys,zs,bs=S.symbols('x y z b')
def M(i,j,k,l):
 return B+1000*(i*(X*X.T)+j*(Y*Y.T)+k*(Z*Z.T))+l*(V*V.T)
A=0
for bits in product(range(2),repeat=4):
 A+=M(*bits).det()*S.prod(t if p else 1-t for t,p in zip([xs,ys,zs,bs],bits))
A=S.expand(A);a=A.subs(bs,0);d=A.coeff(bs)
a0,a1=a.subs(xs,0),a.coeff(xs);d0,d1=d.subs(xs,0),d.coeff(xs)
ell=0
for j,k in product(range(2),repeat=2):
 Q=M(0,j,k,0)
 E0=(X.T*Q.adjugate()*V)[0]
 ell+=E0*(ys if j else 1-ys)*(zs if k else 1-zs)
ell=S.expand(ell)
assert S.expand(a1*d0-a0*d1-1000*ell**2)==0
e=ell.coeff(ys);ell0=ell.subs(ys,0); yl=-ell0/e
ev=lambda p:S.factor(S.cancel(p.subs(ys,yl)))
U=ev(d1*e)
Ud=1340345007669667000*zs+1337671338669667
Ux=804407604400600*zs+1003201598399
assert S.expand(e+12083172146049004000+4032083088037004000000*zs)==0
assert S.expand(U+15000000000*Ux*Ud)==0
assert S.cancel(ev(a1)*e/Ux)==-5000000000*(1005009009010008001000*zs+1001002021035016001)
assert S.cancel(ev(d0)*e/Ud)==-3000*(5021025002993999000*zs+8014983962983999)
assert S.degree(S.gcd(e,U),zs)==0 and S.degree(S.gcd(U,U.diff(zs)),zs)==0
print('e=',e,'U=',U,'d1(y_l)=',ev(d1),'a1(y_l)=',ev(a1),'d0(y_l)=',ev(d0))

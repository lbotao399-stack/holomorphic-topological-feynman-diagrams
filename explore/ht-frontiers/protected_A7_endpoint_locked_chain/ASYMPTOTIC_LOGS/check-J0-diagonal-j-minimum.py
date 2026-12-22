
import re,json,sympy as P,sys
import hashlib
f=open(sys.argv[1]).read()
assert hashlib.sha256(f.encode()).hexdigest()=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761'
j=json.loads(re.search(r'const input=(\{.*?\});',f).group(1))
C=P.Matrix(j['C']); I=j['I']; E=0;J=14;active=[2,3,7,12]; th=P.symbols('t')
Z=P.Matrix.hstack(*C[:,E].T.nullspace())
F=P.zeros(8)
for i in range(17):
 if i in [E,J]: continue
 wt=-1 if i in active else (1000 if i in I or i==16 else 1)
 F+=wt*C[:,i]*C[:,i].T
A=Z.T*F*Z; u=Z.T*C[:,J]; W=Z.T*C[:,active]

from sympy import factor
Sig=P.diag(1,-1,1,-1)
def reduced(A,W,u):
 S=W.T*A.inv()*W; K=S.inv(); V=W.T*A.inv()*u
 I=K*V
 d=(u.T*A.inv()*u)[0]-(V.T*K*V)[0]
 return K,I,P.factor(d),P.factor(A.det()/K.det())

W0=C[:,active];u0=C[:,J];E0=C[:,E]
XX=W0.row_join(E0)
p=XX.gauss_jordan_solve(u0)[0]
K5=(XX.T*F.inv()*XX).inv()
T=P.diag(1,-1,1,-1,1)
print('p',T*p)

from fractions import Fraction
from itertools import permutations
K5=T*K5*T;D=K5[:4,:4]
lam={(i,j):P.factor(D[i,j]**2/(D[i,i]*D[j,j])) for i in range(4) for j in range(i+1,4)}
assert len(set(lam.values()))==6


from itertools import combinations
u=P.symbols('u0:4')
def tree(E):
 seen={0}
 while True:
  out=seen|{b for a,b in E if a in seen}|{a for a,b in E if b in seen}
  if out==seen:return len(seen)==4
  seen=out
ed=list(combinations(range(4),2))
S=P.expand(sum(P.prod(D[i,j]*u[i]*u[j] for i,j in E) for E in combinations(ed,3) if tree(E))/P.prod(u))

z,w=P.symbols('z w')
u0=P.Matrix([1,z,w,w])
A=P.Poly(S.subs({u[i]:u0[i] for i in range(4)}),z)
B=P.Poly((u0.T*D*u0)[0],z)
L=P.Poly((u0.T*K5[:4,4])[0],z)

a,b,c=A.all_coeffs()
rho=P.cancel(b*b/(a*c))
j=P.cancel(256*(rho-3)**3/(rho-4))

n,d=P.fraction(P.cancel(P.diff(rho,w)))
assert all(x<0 for x in P.Poly(n,w).all_coeffs())
assert all(x>0 for x in P.Poly(d,w).all_coeffs())
assert all(x>0 for x in P.Poly(b*b-4*a*c,w).all_coeffs())
Q=P.Poly(P.fraction(P.cancel(2*rho-9))[0],w)
assert Q.degree()==2 and [P.sign(x) for x in Q.all_coeffs()]==[-1,-1,1]
assert Q.eval(P.Rational(3,4001))>0>Q.eval(P.Rational(2,2667))
assert rho.subs(w,0)>P.Rational(9,2) and rho.subs(w,1)<P.Rational(9,2)
print('PASS nonisotrivial diagonal with unique j minimum 1728 in (3/4001,2/2667)')

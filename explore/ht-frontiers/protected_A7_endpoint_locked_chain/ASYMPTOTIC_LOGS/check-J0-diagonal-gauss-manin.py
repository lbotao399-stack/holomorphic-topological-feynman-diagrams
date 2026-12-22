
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

F0=P.expand(z*A.as_expr())
a,b,c=P.symbols('aa bb cc')
u=P.symbols('u0:3')
G=sum(u[j]*z**j for j in range(3))
MM=[];GG=[]
for i in (0,1):
 expr=P.Poly(-z**i*P.diff(F0,w)/2-(a+b*z)*F0-F0*P.diff(G,z)+P.diff(F0,z)*G/2,z)
 sol=next(iter(P.linsolve([expr.nth(j) for j in range(5)],(a,b,*u))))
 MM.append([P.factor(x) for x in sol[:2]])
 GG.append(P.factor(G.subs(dict(zip((a,b,*u),sol)))))
assert min(P.Poly(P.fraction(MM[0][1])[0],w).all_coeffs())>0
assert min(P.Poly(P.fraction(MM[0][1])[1],w).all_coeffs())>0
for row in MM:print('degrees',[(P.Poly(P.fraction(x)[0],w).degree(),P.Poly(P.fraction(x)[1],w).degree()) for x in row])
print('b fact',MM[0][1])
for i in (0,1):
 assert P.cancel(-z**i*P.diff(F0,w)/2-(MM[i][0]+MM[i][1]*z)*F0-F0*P.diff(GG[i],z)+P.diff(F0,z)*GG[i]/2)==0
aa,bb=MM[0];cc,dd=MM[1]
M1=P.factor(aa+dd+P.diff(bb,w)/bb)
M0=P.factor(P.diff(aa,w)+bb*cc-aa*dd-aa*P.diff(bb,w)/bb)
assert [(P.Poly(P.fraction(x)[0],w).degree(),P.Poly(P.fraction(x)[1],w).degree()) for x in (M1,M0)]==[(4,5),(3,5)]
print('PASS exact diagonal Gauss-Manin reduction and scalar PF; beta(w)>0')

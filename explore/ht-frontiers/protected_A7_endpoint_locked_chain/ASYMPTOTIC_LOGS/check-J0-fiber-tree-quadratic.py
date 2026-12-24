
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

assert len([E for E in combinations(ed,3) if tree(E)])==16
M=P.hessian(S,u)/2
assert M.rank()==4 and min(P.Poly(S,*u).coeffs())>0
for i in range(4):
 ss=[u[j] for j in range(4) if j!=i]
 a,b,c=P.Poly(S,u[i]).all_coeffs()
 d=P.Poly(P.expand(b*b-4*a*c),*ss)
 neg=[(e,x) for e,x in d.terms() if x<0]
 assert len(neg)==1 and len(d.terms())==6 and all(x!=0 for e,x in d.terms())
 e,z=neg[0];j,k=[q for q in range(3) if e[q]]
 assert sorted(e)==[0,1,1]
 jj=tuple(2 if q==j else 0 for q in range(3));kk=tuple(2 if q==k else 0 for q in range(3))
 aa,bb=d.coeff_monomial(jj),d.coeff_monomial(kk)
 assert aa>0 and bb>0 and 4*aa*bb==z*z
print('PASS exact positive-parameter squarefree cubic in all four projective-fiber choices')

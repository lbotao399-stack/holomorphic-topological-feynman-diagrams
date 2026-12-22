
import re,json,sympy as P,sys
import hashlib
import hashlib
f=open(sys.argv[1]).read()
assert hashlib.sha256(f.encode()).hexdigest()=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761'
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


curve=P.expand(z*A.as_expr())
tvec=P.Matrix([1,z,w,w])
poles=[(tvec.T*K5[:4,4])[0],(tvec.T*D*tvec)[0]]
def u0(x):return P.Poly(x,z,domain=P.QQ)
PP=u0(curve.subs(w,1))
Pw=u0(P.diff(curve,w).subs(w,1))
for Q in poles:
 Q1=u0(Q.subs(w,1));Qw=u0(P.diff(Q,w).subs(w,1))
 assert PP.gcd(Q1).degree()==0 and Q1.gcd(Q1.diff()).degree()==0
 if Q1.degree()==1:
  a=-Q1.nth(0)/Q1.nth(1)
  ap=-Qw.eval(a)/Q1.diff().eval(a)
  C=Pw+ap*PP.diff()
  cc=C.eval(a)/PP.eval(a)
  B=(cc*PP-C).exquo(u0(z-a))
  g=(-B*PP.diff().invert(PP)).rem(PP)
  out=(B*P.Rational(1,2)-PP*g.diff()+PP.diff()*g*P.Rational(1,2)).exquo(PP)
  print('linear',a,'a-prime',ap,'compact derivative/y signs',P.sign(out.nth(0)),P.sign(out.nth(1)),flush=True)
  assert a==-P.Rational(2632130126,376000625) and ap==-P.Rational(11027014,3008005)
  assert out.degree()==1 and out.nth(0)<0 and out.nth(1)<0
 # quadratic normalized channels at a root: A = QQ[x]/q(x)
 x=P.symbols('a')
 if Q1.degree()==2:
  field=P.QQ.algebraic_field(P.RootOf(Q1.as_expr(),0))
  polyr=P.Poly(Q1.as_expr(),z,domain=field)
  a=field.ext.as_expr();PPf=P.Poly(PP.as_expr(),z,domain=field)
  ap=-Qw.eval(a)/Q1.diff().eval(a)
  Cf=P.Poly(Pw.as_expr()+ap*PP.diff().as_expr(),z,domain=field)
  cc=Cf.eval(a)/PPf.eval(a)
  Bf=(cc*PPf-Cf).exquo(P.Poly(z-a,z,domain=field))
  gf=(-Bf*PPf.diff().invert(PPf)).rem(PPf)
  of=P.Poly(Bf.as_expr()/2-PPf.as_expr()*gf.diff().as_expr()+PPf.diff().as_expr()*gf.as_expr()/2,z,domain=field).exquo(PPf)
  print('quadratic compact derivative/y degree',of.degree(),flush=True)
  assert of.degree()==1
print('PASS exact nonzero normalized third-kind connection in both pole families')


import re,json,sympy as P,sys
f=open(sys.argv[1]).read()
import hashlib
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

K=P.QQ.frac_field(w)
def pp(e):return P.Poly(e,z,domain=K)
PP=pp(z*A.as_expr());xx=pp(z);Psi=pp(A.as_expr());LL=pp(L.as_expr());QQ=pp(B.as_expr())
basis=[P.Integer(1),z,1/LL.as_expr(),1/QQ.as_expr(),z/QQ.as_expr()]
factors=(xx,Psi,LL,QQ)
def reduce(expr):
 an,de=P.fraction(P.cancel(expr));aa,dd=pp(an),pp(de)
 gg=P.Integer(0)
 for q in factors:
  k0=0;rr=dd
  while rr.rem(q).is_zero:
   rr=rr.exquo(q);k0+=1
  br=PP.rem(q).is_zero
  for k in range(k0,0 if br else 1,-1):
   dd0=dd.exquo(q**k)
   if br:
    pp0=PP.exquo(q);v=(P.Rational(1,2)-k)*pp0*q.diff()
    b=(aa.rem(q)*dd0.invert(q)*v.invert(q)).rem(q)
    op=PP*b.diff()+(PP.diff()*P.Rational(1,2)-k*pp0*q.diff())*b
    pass
   else:
    v=-(k-1)*PP*q.diff()
    b=(aa.rem(q)*dd0.invert(q)*v.invert(q)).rem(q)
    op=q*(PP*b.diff()+PP.diff()*b*P.Rational(1,2))-(k-1)*PP*q.diff()*b
    pass
   aa=(aa-dd0*op).exquo(q)
   dd=dd.exquo(q)
 H,rr=aa.div(dd)
 assert H.degree()<=1
 rr=rr*(LL*QQ).exquo(dd)
 rL=(rr*QQ.invert(LL)).rem(LL)
 rQ=(rr*LL.invert(QQ)).rem(QQ)
 row=[H.nth(0),H.nth(1),rL.nth(0),rQ.nth(0),rQ.nth(1)]
 assert rr==rL*QQ+rQ*LL
 return row
CC=[]
for f in basis:
 CC.append(reduce(P.diff(f,w)-f*P.diff(PP.as_expr(),w)/(2*PP.as_expr())))
 print("row",len(CC),flush=True)
# Guard expression from original diagonal detector.
plain=[P.Poly(z,z),A,B,L]
guard=P.Poly(A.discriminant()*B.discriminant()*P.prod(P.resultant(q.as_expr(),r.as_expr(),z) for q,r in combinations(plain,2)),w,domain=P.QQ).sqf_part()
for row in CC:
 for t in row:
  de=P.Poly(P.fraction(P.cancel(t))[1],w,domain=P.QQ).sqf_part()
  assert guard.rem(de).is_zero
print('PASS exact rational rank-five connection; denominators supported on Hermite guards')

G=B.discriminant()*P.resultant(L.as_expr(),PP.as_expr(),z)*P.resultant(B.as_expr(),PP.as_expr(),z)
assert P.cancel(sum(CC[i][i] for i in range(5))+P.diff(G,w)/(2*G))==0
print("PASS exact symbolic connection trace equals −G'/2G")

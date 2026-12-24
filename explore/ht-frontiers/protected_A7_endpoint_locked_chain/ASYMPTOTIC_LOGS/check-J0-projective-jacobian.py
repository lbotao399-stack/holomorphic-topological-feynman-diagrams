
import hashlib,json,re,sys
from itertools import product
from pathlib import Path
import sympy as P
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761"
src=json.loads(re.search(r"const input=(\{.*?\});",raw.decode()).group(1))
aff=json.loads(Path(sys.argv[2]).read_bytes())
assert hashlib.sha256(json.dumps(aff,sort_keys=True,separators=(',',':')).encode()).hexdigest()=="e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8"
C=P.Matrix(src['C']); I=set(src['I']); E=src['edges'].index([0,4]); J=src['edges'].index([6,7])
active=[src['edges'].index([0,8]),src['edges'].index([1,2]),src['edges'].index([2,3]),src['edges'].index([5,6])]
assert (E,J,active)==(0,14,[2,3,7,12])
F=P.zeros(8)
for j in range(17):
 if j in (E,J):continue
 wt=-1 if j in active else (1000 if j in I or j==16 else 1)
 F+=wt*C[:,j]*C[:,j].T
X=C[:,active+[E]]*P.diag(1,-1,1,-1,1)
one=P.ones(5,1)
assert X*one==-C[:,J]
K=(X.T*F.inv()*X).inv()
assert K==K.T and min(K)>0
c=F.det()/K.det()
assert c==4017022008

D=K[:4,:4];k=K[:4,4];h=K[4,4]
B=P.Matrix([[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]])
for ratio in ((1,1,1,1),(1,100,1,1),(1,1000,1,1),(3,5,7,11)):
 u=P.Matrix(ratio)/sum(ratio);t=D*u
 p=P.diag(*(1/x for x in t))*u;q=sum(p);s=p/q
 Q=P.eye(4)-P.diag(*p)*D
 tau=P.trace(Q.adjugate())
 DP=P.diag(*(1/x for x in t))*Q
 DS=(P.eye(4)-s*P.ones(1,4))*DP*B/q
 assert Q.adjugate()==tau*u*t.T/(u.dot(t))
 assert DS[:3,:].det()==tau/(q**4*P.prod(t))>0
 def ma(r):
  Y=P.diag(*(r*z for z in s))
  return c*(P.eye(4)+Y*D).row_join(Y*k).col_join(k.T.row_join(P.Matrix([[h]]))).det()
 assert ma(-q)==c*tau*k.dot(u)**2/u.dot(t)>0
 r=P.symbols('r')
 assert P.diff(c*(P.eye(4)+r*P.diag(*s)*D).det(),r).subs(r,-q)==c*tau/q>0
print("PASS exact projective Jacobian and both radial determinant-factor identities at 4 rational angular witnesses")

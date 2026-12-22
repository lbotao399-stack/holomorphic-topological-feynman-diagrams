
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
def evaluate_poly(key,z):
 return sum(int(aff[key][mask])*P.prod(z[i] for i in range(5) if mask>>i&1) for mask in range(32))
# Each raw box corner verifies the generated multilinear polynomial,
# compact a and d Schur formulas, and determinant normalization.
for z in product(range(2),repeat=5):
 x=z[:4]; th=z[4]; y=[1/P.Integer(1+q) for q in x]; Y=P.diag(*y)
 M=F+sum((P.Integer(1+x[i])*X[:,i]*X[:,i].T for i in range(4)),P.zeros(8))+th*X*one*one.T*X.T
 MM=M.row_join(X[:,4]).col_join(X[:,4].T.row_join(P.zeros(1)))
 Kt=K+th*one*one.T; D=Kt[:4,:4]; k=Kt[:4,4]; h=Kt[4,4]
 d=P.det(P.eye(4)+Y*D)*c
 a=P.det((P.eye(4)+Y*D).row_join(Y*k).col_join(k.T.row_join(P.Matrix([[h]]))))*c
 scale=P.prod(y)
 assert d==-MM.det()*scale==evaluate_poly('d',z)*scale
 assert a==M.det()*scale==evaluate_poly('a',z)*scale
print("PASS pinned Gram exact positive signed five-coordinate reduction; all 32 compact a,d identities")

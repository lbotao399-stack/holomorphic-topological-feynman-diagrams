import sympy as S
from sympy.polys.rings import ring
from pathlib import Path
import base64,zlib,hashlib,json
h=S.Symbol('h');var=S.Symbol('x');R,x=ring('h',S.QQ)
raw=zlib.decompress(base64.b64decode(Path(__file__).with_name('MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_matrix.txt').read_bytes()))
assert hashlib.sha256(raw).hexdigest()=='9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2'
g=json.loads(raw)
R0=[[(-R(S.sympify(g[j][i][0],locals={'h':h})),R(S.sympify(g[j][i][1],locals={'h':h}))) for j in range(11)]for i in range(11)]
D=R.one
for row in R0:
 for a,b in row:D=D.lcm(b)
assert D.degree()==33
fac=sorted(D.factor_list()[1],key=lambda f:f[0].degree())
print([(f.degree(),e)for f,e in fac],flush=True)
P,one=next((f,e)for f,e in fac if f.degree()==16);assert one==1
assert P.gcd(P.diff(x)).degree()==0
def residue(f):
 vals=[]
 for row in R0:
  v=[]
  for a,b in row:
   if b.rem(f):v.append(R.zero);continue
   z=b.exquo(f)
   A,B,C=(z*f.diff(x)).gcdex(f); assert C.degree()==0
   v.append((a*A/C).rem(f))
  vals.append(v)
 return vals
A=residue(P)
assert (sum(A[i][i]for i in range(11))-1).rem(P)==0
i,j=next((i,j)for i in range(11)for j in range(11)if A[i][j] and A[i][j].gcd(P).degree()==0)
for k in range(11):
 for l in range(11):assert (A[i][j]*A[k][l]-A[k][j]*A[i][l]).rem(P)==0
print('degree16 rank1 trace1 all roots; pivot',i,j,flush=True)
for a in [1,2,3,4,6,9]:
 f=x-a
 assert D.rem(f)==0 and D.exquo(f).rem(f)!=0
 M=S.Matrix([[c.as_expr() for c in b]for b in residue(f)])
 Rk=M.rank()
 poly=M.charpoly(var).as_expr()
 assert S.expand(poly-(var**11 if a in (1,4,9) else var**9*(var-1)**2))==0
 print('simple residue',a,S.factor(poly),Rk,flush=True)

from pathlib import Path
from fractions import Fraction as F
from math import comb
import base64,zlib,hashlib,json,ast,sys
import sympy as S
from sympy.polys.matrices import DomainMatrix
h=S.Symbol('h'); QQ=S.QQ;n=11;dep=12
def unfold(k):
 return tuple([int(c) for c in S.Poly(a,h).all_coeffs()][::-1]for a in S.cancel(k).as_numer_denom())
raw_matrix=zlib.decompress(base64.b64decode(Path(__file__).with_name('MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_matrix.txt').read_bytes()))
assert hashlib.sha256(raw_matrix).hexdigest()=='9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2'
G0=json.loads(raw_matrix)
g=[[unfold(S.sympify(a,locals={'h':h})/S.sympify(b,locals={'h':h}))for a,b in r]for r in G0]
raw=zlib.decompress(base64.b64decode(Path(__file__).with_name('MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_source.txt').read_bytes()))
assert hashlib.sha256(raw).hexdigest()=='4b2ff3bb7f67b4a5893dab0bc54ea649dac853786f440ac98c2dd069b6c34fcb'
p=[unfold(t) for t in S.sympify(raw.decode(),locals={'h':h})]
assert len(p)==n
def tj(f,x):
 return [sum(a*comb(i,j)*x**(i-j) for i,a in enumerate(f) if i>=j) for j in range(dep)]
def rj(ab,x):
 f,d=(tj(z,x) for z in ab);out=[]
 assert d[0]
 for k in range(dep):
  out.append(F(f[k]-sum(out[i]*d[k-i] for i in range(k)),d[0]))
 return out
def unpack(h0):
 prefix=Path(__file__).parent
 c=b''.join((prefix/f'MIXED_FOUR_TERMINAL_EXPONENTIAL_H{h0}_payload{i}.txt').read_bytes().strip()for i in (1,2))
 return [F(a,b)for a,b in ast.literal_eval(zlib.decompress(base64.b64decode(c)).decode())][-11:]
for x in map(int,sys.argv[1:] or [16,25,36]):
 G=[[rj(a,x)for a in row]for row in g];q=[rj(a,x)for a in p];out=[]
 for order in range(12):
  out.append([t[0]for t in q]); m=len(q[0])-1
  q=[[(k+1)*q[j][k+1]+sum(q[i][l]*G[i][j][k-l] for i in range(n)for l in range(k+1))for k in range(m)]for j in range(n)]
 expect=unpack(x)
 assert all(sum(expect[i]*out[i][j] for i in range(n))==out[n][j] for j in range(n))
 X=DomainMatrix([[QQ(c)for c in row]for row in out[:n]],(n,n),QQ)
 assert X.det()!=0
 print('independent chart Krylov rank11 and exact E11 relation',x,flush=True)
